"""History-backed execution of the post-mapping quality stages."""
import os
from pathlib import Path
import shutil
import signal
import time

from fastqc_analyzer.quality import interpret
from . import NGSME_VERSION, bridge, calling, cycle, mapme_adapter, resource_manager
from .caller_profiles import stage
from .io import atomic, encoded, read_json
from .java_runtime import JavaMemoryError, QualityRunner, java_environment
from .multiqc_content import mapme_table, variant_table
from .validation import require
from .writer import now


class QualityRun:
    def __init__(self, context, folder, tools, conda, threads=None, memory_mb=None, *, resume=None, notify=None):
        self.context = context
        self.root = folder
        self.tools = tools
        self.conda = str(conda)
        self.threads = threads
        self.memory_mb = memory_mb
        self.notify = notify or (lambda message: print(message, flush=True))
        self.resume = resume

    def command(self, tool, *args, java=None):
        spec = self.tools[tool]
        # WSL can export DISPLAY even when no X server is reachable. Let Java
        # render BAM QC reports headlessly, after Conda has activated the tool.
        headless = tool == 'qualimap' and args[:1] == ('bamqc',)
        env = java_environment(java, headless=headless) if java else []
        return [self.conda,'run','--no-capture-output','--prefix',spec['prefix'],
                *env,spec['executable'],*map(str,args)]

    def step(self, key, tool, inputs, operation):
        if self.resume is not None:
            restored = self.resume.restore(key, inputs)
            if restored is not None:
                return restored
        c,h = bridge.context(self.context)
        folder = self.root/key
        folder.mkdir(parents=True,exist_ok=False)
        runner = QualityRunner(folder, tool, self.memory_mb, self.threads, self.notify)
        runner.work.mkdir()
        runner.log.touch()
        version = (self.tools.get(tool,{}).get('version') or NGSME_VERSION).splitlines()[0][:200]
        execution = dict(tool_name=tool,tool_version=version,argv=[tool,key],
                         cwd={'type':'project_relative','path':runner.work.relative_to(h.root).as_posix()},
                         started_at=now(),finished_at=None,exit_code=None,log_artifact_ids=[],environment_artifact_id=None)
        cycle.start_step(self.context,key,inputs,execution=execution)
        started = time.monotonic()
        prior = {sig:signal.signal(sig,runner.stop) for sig in (signal.SIGINT,signal.SIGTERM)}
        files, extra = [], {}
        error_code = 'QC_FAILED'
        status, reason, rc = 'failed','Выполнение прервано',1
        try:
            signatures = {p:calling.signature(p) for p in inputs}
            files, extra = operation(runner)
            runner.check()
            for p,before in signatures.items():
                require(calling.signature(p)==before,'Во время обработки изменился входной файл: '+str(p))
            require(all(f.is_file() and f.stat().st_size for f in files),'Ожидаемые результаты отсутствуют: '+key)
            status, reason, rc = 'succeeded','Результаты проверены',0
        except (calling.Cancelled,KeyboardInterrupt):
            status, reason, rc = 'cancelled','Остановлено пользователем',130
            raise
        except Exception as exc:
            status, reason, rc = 'failed',str(exc),1
            if isinstance(exc, resource_manager.ResourceError):
                error_code = 'RESOURCE_BLOCKED'
            elif isinstance(exc, JavaMemoryError):
                error_code = 'JAVA_OOM'
            raise
        finally:
            for sig,old in prior.items(): signal.signal(sig,old)
            with runner.log.open('a',encoding='utf8') as log: log.write('\n'+reason+'\n')
            if runner.java_argv:
                execution['argv'] = runner.java_argv
                if status == 'failed' and runner.commands:
                    last = runner.commands[-1]
                    codes = last.get('exit_codes', [])
                    if len(codes) == 1 and (codes[0] or error_code == 'JAVA_OOM'):
                        execution['argv'] = last['pipeline'][0]
                        rc = codes[0]
            elif runner.commands and not runner.resources['decisions']:
                execution['argv'] = runner.commands[0]['pipeline'][0]
            execution.update(finished_at=now(),exit_code=rc)
            evidence = [runner.log] + ([folder/'commands.json'] if runner.commands else [])
            if status != 'succeeded':
                extra = {}
            if runner.resource_path.is_file():
                evidence.append(runner.resource_path)
                extra['ngsme.java_resources'] = runner.resources
            cycle.finish_step(self.context,status,reason,evidence+(files if status=='succeeded' else []),
                              error={'code':error_code,'message':reason,'details':{}} if status=='failed' else None,
                              extensions=extra, execution=execution,seconds=time.monotonic()-started)
        if self.resume is not None:
            self.resume.save(key, files, extra, evidence)
        return files

    def skip_bqsr(self, reason='Пользователь явно выбрал пропуск BQSR'):
        for key in ('qc.bqsr.train','qc.bqsr.apply'):
            cycle.start_step(self.context,key)
            cycle.finish_step(self.context,'skipped',reason)

    def bam_input(self,r,bam):
        alias = r.work/'input.bam'
        alias.symlink_to(Path(bam).resolve(strict=True))
        idx = calling.sidecar(bam,'.bai')
        if idx: (r.work/'input.bam.bai').symlink_to(idx)
        else: r.run(stage('Индекс входного BAM',[self.tools['samtools']['executable'],'index','input.bam']))

    def reference(self,r,ref):
        alias = r.work/'ref.fa'
        alias.symlink_to(Path(ref).resolve(strict=True))
        sam = self.tools['samtools']['executable']
        for target,existing,args in [('ref.fa.fai',calling.sidecar(ref,'.fai'),['faidx','ref.fa']),
                                     ('ref.dict',None,['dict','-o','ref.dict','ref.fa'])]:
            if existing and self.resume is not None:
                # ApplyBQSR must also work when the training directory is restored.
                shutil.copy2(existing, r.work/target)
            elif existing: (r.work/target).symlink_to(existing)
            else: r.run(stage('Словарь/индекс FASTA',[sam,*args]))

    def verify_bam(self,r,name):
        sam = self.tools['samtools']['executable']
        r.run(stage('Проверка BAM',[sam,'quickcheck','-v',name]))
        r.run(stage('Индекс BAM',[sam,'index',name]))
        for f in ('input.bam',name):
            r.run(stage('Число и распределение записей BAM',[sam,'idxstats',f],stdout=f+'.counts'))
            r.run(stage('Заголовок BAM',[sam,'view','-H',f],stdout=f+'.header'))
        def dictionary(f):
            return [l for l in (r.work/(f+'.header')).read_text().splitlines() if l.startswith(('@SQ\t','@RG\t'))]
        def tags(lines):
            return [tuple(sorted(line.split('\t')[1:])) for line in lines]
        require(tags(dictionary(name))==tags(dictionary('input.bam')), 'Изменился словарь BAM или группы прочтений')
        require((r.work/(name+'.counts')).read_bytes()==(r.work/'input.bam.counts').read_bytes(),
                'Изменилось число картированных/некартированных записей BAM')
        return [r.work/name,r.work/(name+'.bai')]

    def mark(self,bam):
        def command(plan):
            spec = self.tools['picard']
            # Bioconda's launcher may force en_US.UTF-8 even where the locale is
            # not installed. Java then cannot resolve a non-ASCII working path.
            # Launch its own matching jar/JRE; preserve argv and the Conda prefix.
            launcher = Path(spec['executable'])
            jar = launcher.resolve().with_name('picard.jar')
            java = Path(spec['prefix'])/'bin'/'java'
            heap = f'-Xmx{plan["heap_mb"]}m'
            if jar.is_file() and os.access(java, os.X_OK):
                cmd = [self.conda, 'run', '--no-capture-output', '--prefix', str(spec['prefix']),
                       *java_environment(plan), 'LC_ALL=C.UTF-8', str(java), heap, '-jar', str(jar)]
            else:  # Custom/non-Bioconda launchers retain their original interface.
                cmd = self.command('picard', heap, java=plan)
            return [*cmd, 'MarkDuplicates', 'I=input.bam', 'O=marked.bam',
                    'M=markduplicates_metrics.txt','REMOVE_DUPLICATES=false','TMP_DIR=.']
        def execute(r):
            self.bam_input(r,bam)
            r.java('Picard MarkDuplicates', command)
            return self.verify_bam(r,'marked.bam')+[r.work/'markduplicates_metrics.txt'], {}
        return self.step('qc.markduplicates','picard',[bam],execute)

    def recalibrate(self,bam,ref,sites):
        def gatk(r, action, *args):
            label = 'Индекс known-sites' if action == 'IndexFeatureFile' else action
            r.java(label, lambda plan: self.command('gatk4', '--java-options', f'-Xmx{plan["heap_mb"]}m',
                                                    action, *args, java=plan))
        def train(r):
            self.bam_input(r,bam)
            self.reference(r,ref)
            arguments = []
            for i,site in enumerate(sites,1):
                suffix = '.vcf.gz' if str(site).lower().endswith('.gz') else '.vcf'
                alias = f'known-{i}{suffix}'
                (r.work/alias).symlink_to(Path(site).resolve(strict=True))
                ext = '.tbi' if suffix.endswith('.gz') else '.idx'
                index = calling.sidecar(site,ext)
                if index: (r.work/(alias+ext)).symlink_to(index)
                else: gatk(r, 'IndexFeatureFile', '-I', alias)
                arguments.extend(['--known-sites',alias])
            gatk(r, 'BaseRecalibrator', '-I','input.bam','-R','ref.fa',*arguments,'-O','recal_data.table')
            files = [r.work/'recal_data.table']
            if self.resume is not None:
                files.extend([r.work/'ref.fa.fai', r.work/'ref.dict'])
            return files,{}
        table = self.step('qc.bqsr.train','gatk4',[bam,ref,*sites],train)[0]
        def apply(r):
            self.bam_input(r,bam)
            (r.work/'ref.fa').symlink_to(Path(ref).resolve(strict=True))
            for name in ('ref.fa.fai','ref.dict'):
                (r.work/name).symlink_to((table.parent/name).resolve(strict=True))
            (r.work/'recal.table').symlink_to(table)
            gatk(r, 'ApplyBQSR', '-I','input.bam','-R','ref.fa','--bqsr-recal-file','recal.table',
                 '--create-output-bam-index','false','-O','recalibrated.bam')
            return self.verify_bam(r,'recalibrated.bam'),{}
        bam,index = self.step('qc.bqsr.apply','gatk4',[bam,ref,table],apply)
        return bam,index,table

    def qualimap(self,bam):
        def execute(r):
            self.bam_input(r,bam)
            r.java('Qualimap BAM QC', lambda plan: self.command(
                'qualimap','bamqc','-bam','input.bam','-nt',plan['threads'],
                '-outdir','qualimap','-outformat','HTML',f'--java-mem-size={plan["heap_mb"]}M', java=plan))
            out = r.work/'qualimap'
            require((out/'qualimapReport.html').is_file() and (out/'genome_results.txt').is_file(),'Qualimap не создал HTML и таблицу')
            return [p for p in sorted(out.rglob('*')) if p.is_file() and p.stat().st_size],{}
        self.step('qc.qualimap','qualimap',[bam],execute)
        return self.root/'qc.qualimap/work/qualimap'

    def multiqc(self,groups,calling_report=None,mapme_reports=()):
        require(groups,'Для MultiQC не найдены исходные отчёты')
        def execute(r):
            inputs = []
            fastqc_count = 0
            depth = 1
            for label,paths in groups.items():
                require(not Path(label).is_absolute() and '..' not in Path(label).parts, 'Недопустимый каталог отчётов MultiQC')
                for p in paths:
                    relative = Path(label)
                    if p.name.endswith('_fastqc.zip'):
                        # MultiQC derives sample names from Filename inside the ZIP.
                        # A distinct directory also distinguishes renamed archives.
                        relative = relative/p.name
                        fastqc_count += 1
                    folder = r.work/'sources'/relative
                    folder.mkdir(parents=True, exist_ok=True)
                    depth = max(depth, len(relative.parts))
                    alias=folder/p.name
                    # MultiQC embeds resolved paths in the HTML source-file list.
                    link_or_copy(p.resolve(strict=True),alias)
                    inputs.append(alias.relative_to(r.work).as_posix())
            sections = {}
            if calling_report is not None:
                sections['VariantCalling'] = variant_table(read_json(calling_report))
            if mapme_reports:
                sections['MapMe'] = mapme_table(mapme_reports)
            artifacts = []
            for label, section in sections.items():
                custom = r.work/'sources'/label/(section['id']+'_mqc.json')
                atomic(custom, encoded(section, True))
                inputs.append(custom.relative_to(r.work).as_posix())
                artifacts.append(custom)
            (r.work/'files.txt').write_text('\n'.join(inputs)+'\n',encoding='utf8')
            r.run(stage('MultiQC',self.command('multiqc','--file-list','files.txt','--dirs','--dirs-depth',str(depth),'--fullnames',
                         '--template','default','--data-dir','--data-format','tsv','--outdir','summary','--filename','multiqc_report.html')))
            out=r.work/'summary'
            require((out/'multiqc_report.html').is_file(),'MultiQC не создал HTML')
            multiqc_table(out)
            for label, section in sections.items():
                require(any(out.glob('*/multiqc_'+section['id']+'.txt')), 'MultiQC не включил таблицу ' + label)
            if fastqc_count:
                tables = list(out.glob('*/multiqc_fastqc.txt'))
                observed = 0
                if len(tables) == 1:
                    with tables[0].open(encoding='utf-8-sig') as table:
                        next(table, None)
                        observed = sum(1 for row in table if row.strip())
                require(observed == fastqc_count, f'MultiQC включил {observed} из {fastqc_count} отчётов FastQC')
            return [r.work/'files.txt',*artifacts,*[p for p in sorted(out.rglob('*')) if p.is_file() and p.stat().st_size]],{}
        sources = [p for paths in groups.values() for p in paths]
        if calling_report is not None:
            sources.append(calling_report)
        for _,_,work in mapme_reports:
            sources.extend([work/mapme_adapter.RUN, work/mapme_adapter.SUMMARY])
        self.step('qc.multiqc','multiqc',sources,execute)
        return self.root/'qc.multiqc/work/summary'

    def analyze(self,inputs,scopes=None):
        def execute(r):
            result = interpret(inputs,scopes)
            path = r.work/'quality-analysis.json'
            atomic(path,encoded(result,True))
            summary=[{'tool':s['tool'],'name':s['name'],'status':s['status'],'file':s['file'],
                      'metrics':len(s['metrics'])} for s in result['sections']]
            return [path],{'ngsme.quality_sections':summary}
        out, = self.step('qc.interpret_alignment','fastqc-analyzer',[p for _,p in inputs],execute)
        return out


def multiqc_table(folder):
    tables=list(folder.glob('*/multiqc_general_stats.txt'))
    require(len(tables)==1,'MultiQC должен создать одну общую таблицу')
    return tables[0]


def link_or_copy(source,dest):
    dest.parent.mkdir(parents=True,exist_ok=True)
    try: os.link(source,dest)
    except OSError as exc:
        import errno
        if exc.errno!=errno.EXDEV: raise
        shutil.copy2(source,dest)
