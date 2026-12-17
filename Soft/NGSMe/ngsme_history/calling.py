"""Interactive variant calling and its append-only NGSMe project history."""
from __future__ import annotations

import argparse
from contextlib import ExitStack, nullcontext
from datetime import datetime
from functools import partial
import gzip
import json
import math
import os
from pathlib import Path
import re
import shlex
import shutil
import signal
import subprocess
import sys
import textwrap
import time

from .bridge import context, emit, register, save
from .caller_profiles import FIELDS, caller_commands, clair_workspace, command, stage
from .io import atomic, digest, encoded, read_json
from .validation import HistoryError, require
from .writer import artifact, now, uid
from .wizard_window import WizardWindow
from . import NGSME_VERSION, monitor_events as monitor, monitor_memory


class Cancelled(Exception):
    pass


def answer(prompt, default='', *, choices=(), notice='', window=None):
    try:
        if window:
            value = window.read(prompt, default, choices, notice).strip()
        else:
            if notice: print(notice)
            for i, item in enumerate(choices, 1): print(f'[{i}] {item}')
            value = input(prompt + (f' [{default}]' if default else '') + ' > ').strip()
    except EOFError:
        raise Cancelled()
    if value.lower() == 'q':
        raise Cancelled()
    return value or default


def local_file(value, base):
    path = (base/Path(value).expanduser()).resolve(strict=True)
    require(path.is_file(), f'Файл недоступен: {path}')
    require(all(ord(c) >= 32 and ord(c) != 127 for c in str(path)), 'Недопустимый символ в пути')
    return path


def pick_file(label, files, base, project, *, ask=answer, notice=''):
    candidates = sorted(set(files))
    names = [str(path.relative_to(project)) for path in candidates]
    while True:
        v = ask(label + ' — номер или путь к файлу', '1' if len(candidates) == 1 else '',
                choices=names, notice=notice)
        if v.isdecimal() and 1 <= int(v) <= len(candidates):
            return candidates[int(v)-1].resolve(strict=True)
        try:
            if v:
                return local_file(v, base)
        except (OSError, HistoryError) as exc:
            notice = str(exc)


def bams(project):
    # Prefer imported BAMs and published results when a legacy path is a hard link.
    seen = set()
    prefixes = ('BAM','Results','FASTA','Fasta','fasta','Mapping','Quality','runs')
    for root in [project/name for name in prefixes]+[project]:
        for folder, dirs, files in os.walk(root):
            dirs[:] = sorted(d for d in dirs if not d.startswith('.') and
                             d not in ('VariantCalling','inputs','logs','reference','jobs','work','sources','qc') and
                             not (root==project and Path(folder)==project and d in prefixes))
            for name in sorted(files):
                p=Path(folder)/name
                if not name.lower().endswith('.bam') or not p.is_file(): continue
                st=p.stat()
                if (st.st_dev,st.st_ino) not in seen:
                    seen.add((st.st_dev,st.st_ino))
                    yield p


def option_value(value, kind):
    v = str(value)
    if isinstance(kind, tuple):
        return next((s for s in kind if s.lower() == v.lower()), None)
    if kind in ('number', 'fraction'):
        try:
            n = float(v)
            if math.isfinite(n) and n >= 0 and (kind != 'fraction' or n <= 1):
                return v
        except ValueError:
            pass
    elif re.fullmatch(r'[0-9]{1,9}', v):
        n = int(v)
        if (kind == 'nonnegative' or kind == 'quality' and n <= 255 or
                kind == 'positive' and n >= 1 or kind == 'threads' and 1 <= n <= 1024):
            return str(n)
    return None


def options(tool, *, ask=answer):
    config = {}
    for key, prompt, default, kind in FIELDS[tool]:
        notice = ''
        while True:
            v = ask(prompt + (' ('+' / '.join(kind)+')' if isinstance(kind, tuple) else ''), default, notice=notice)
            normalized = option_value(v, kind)
            if normalized is not None:
                config[key] = normalized
                break
            notice = 'Значение вне допустимого диапазона.'
    return config


def bam_header(conda, prefix, path):
    p = subprocess.run(monitor.native_argv(command(conda, prefix, 'samtools', 'view', '-H', path)),
                       capture_output=True, text=True, check=False)
    require(p.returncode == 0, f'Не удалось прочитать заголовок {path}: {p.stderr.strip()}')
    contigs, samples, order = {}, set(), None
    for line in p.stdout.splitlines():
        tag, *fields = line.split('\t')
        values = dict(x.split(':', 1) for x in fields if ':' in x)
        if tag == '@HD':
            order = values.get('SO')
        elif tag == '@SQ':
            name = values['SN']
            require(name not in contigs, 'Повторяющийся @SQ: '+name)
            contigs[name] = int(values['LN'])
        elif tag == '@RG' and values.get('SM'):
            samples.add(values['SM'])
    require(order in (None, 'coordinate') and contigs, 'Нужен BAM, отсортированный по координатам, с @SQ')
    require(len(samples) <= 1, 'В одном BAM обнаружено несколько биологических образцов')
    return {'contigs': contigs, 'sample': next(iter(samples), None), 'sort_order': order}


def signature(path):
    s = Path(path).stat()
    return [s.st_dev, s.st_ino, s.st_size, s.st_mtime_ns]


def sidecar(source, suffix):
    names = [Path(str(source)+suffix)]
    if suffix == '.bai':
        names.append(Path(source).with_suffix('.bai'))
    return next((p.resolve() for p in names if p.is_file() and p.stat().st_size and
                 p.stat().st_mtime_ns >= Path(source).stat().st_mtime_ns), None)


def planned_steps(plan):
    inputs = plan['inputs']
    def sam(tool, *args):
        return command(plan['conda'], plan['sam_prefix'], tool, *args)
    prep = []
    aliases = [('bam', 'reads.bam')] + ([('tumor', 'tumor.bam')] if 'tumor' in inputs else [])
    prep.append(stage('Проверка BAM', sam('samtools', 'quickcheck', '-v', *(name for _, name in aliases))))
    if 'fai' not in inputs:
        prep.append(stage('Индекс референса', sam('samtools', 'faidx', 'ref.fa')))
    for role, name in aliases:
        if role+'_index' not in inputs:
            prep.append(stage('Индекс '+name, sam('samtools', 'index', '-b', name)))
        chrom = min(plan['headers'][role]['contigs'])
        prep.append(stage('Чтение по индексу '+name, sam('samtools', 'view', '-c', name, chrom+':1-1')))
    after = []
    if plan['tool'] == 'strelka' and 'targets' in inputs:
        after += [stage('Сжатие BED', sam('bgzip', '-c', 'targets.bed'), stdout='targets.bed.gz'),
                  stage('Индекс BED', sam('tabix', '-p', 'bed', 'targets.bed.gz'))]
    call, products = caller_commands(plan)
    return prep, after+call, products


def make_plan(project, conda, prefix, sam_prefix, tool, opts, inputs, sample=None):
    project = Path(project).resolve(strict=True)
    inputs = {k: str(Path(v).resolve(strict=True)) for k, v in inputs.items()}
    require(Path(inputs['reference']).suffix.lower() in ('.fasta', '.fa', '.fna', '.fsa'),
            'Выберите несжатый референс FASTA (.fa, .fna, .fsa, .fasta)')
    require(tool != 'vardict-java' or 'targets' in inputs, 'Для VarDict требуется BED с целевыми областями')
    require(('tumor' in inputs) == (tool == 'strelka' and opts['mode'] == 'somatic'),
            'Для соматического режима нужны отдельные BAM нормы и опухоли')
    headers = {}
    for role in ('bam', 'tumor'):
        if role not in inputs:
            continue
        require(Path(inputs[role]).suffix.lower() == '.bam', 'Выберите BAM: '+inputs[role])
        headers[role] = bam_header(conda, sam_prefix, inputs[role])
        if role == 'tumor':
            require(not os.path.samefile(inputs['bam'], inputs['tumor']), 'Выбран один файл для опухоли и нормы')
            require(headers[role]['sample'] != headers['bam']['sample'] or not headers[role]['sample'],
                    'Метки образцов SM совпадают у опухоли и нормы')
        index = sidecar(inputs[role], '.bai')
        if index: inputs[role+'_index'] = str(index)
    if tool == 'speedseq':
        require(headers['bam']['sample'], 'SpeedSeq требует @RG с меткой образца SM')
    fai = sidecar(inputs['reference'], '.fai')
    if fai: inputs['fai'] = str(fai)
    destination = project/'VariantCalling'
    require(not destination.is_symlink(), 'VariantCalling должна быть обычной папкой проекта')
    directory = destination/(datetime.now().strftime('%Y%m%d-%H%M%S')+'-'+tool+'-'+uid()[:8])
    meta = sorted((Path(prefix)/'conda-meta').glob(tool+'-*.json'))
    version = next((str(m['version']) for m in map(read_json, meta) if m.get('name') == tool), None)
    if tool == 'deepvariant' and not (Path(prefix)/'bin/run_deepvariant').is_file(): version = '1.9.0 (CPU image)'
    if tool == 'speedseq' and digest(Path(prefix)/'bin/speedseq') == '1832bbd1188607a91e27f2b913262ae194701116e70e7adfa1f04fd87c7c28cd':
        version = '0.1.2'
    plan = dict(schema_version='1.0', ngsme_version=NGSME_VERSION, tool=tool, tool_version=version,
                project=str(project), directory=str(directory), conda=str(conda), prefix=str(prefix),
                sam_prefix=str(sam_prefix), sample_id=sample or headers.get('tumor',headers['bam'])['sample'] or project.name,
                options=opts, inputs=inputs, headers=headers, signatures={k:signature(v) for k,v in inputs.items()})
    plan['prepare'], plan['calling'], plan['products'] = planned_steps(plan)
    return plan


def preview(plan):
    lines = [f"Variant Calling — {plan['tool']} ({plan['tool_version'] or 'версия не указана'})",
             'Образец: '+plan['sample_id'], 'Рабочий каталог: '+plan['directory']+'/work',
             *[f'{k} = {v}' for k,v in plan['inputs'].items()],
             *[f'{k} = {v}' for k,v in plan['options'].items()],
             'Область: '+('выбранный BED' if 'targets' in plan['inputs'] else 'весь референс'),
             'Прочие опции используют стандартные значения установленной версии.',
             'Команды в порядке выполнения:']
    for st in plan['prepare']+plan['calling']:
        cmdline = ' | '.join(shlex.join(cmd) for cmd in st['pipeline'])
        lines.append(st['label']+' — '+cmdline+(' > '+shlex.quote(st['stdout']) if st['stdout'] else ''))
    for name, dest in plan['products'].items():
        lines.append(name+' → '+str(Path(plan['directory'])/'results'/dest))
    return lines


def help_lines(plan):
    tool = plan['tool']
    guides = {
        'freebayes': [('freebayes','--help')], 'nvc': [('naive_variant_caller.py','--help')],
        'speedseq': [('speedseq','var','-h')], 'varscan': [('varscan','mpileup2cns','-h')],
        'bcftools': [('bcftools','mpileup','-h'),('bcftools','call','-h')],
        'vardict-java': [('vardict-java','-h')], 'clair3': [('run_clair3.sh','--help')],
        'platypus-variant': [('platypus','callVariants','--help')], 'octopus': [('octopus','--help')]}
    if tool=='deepvariant':
        ref=Path(plan['prefix'])
        guides[tool]=[('run_deepvariant','--helpfull')] if (ref/'bin/run_deepvariant').is_file() else [
            ('apptainer','exec','--cleanenv',ref/'share/ngsme/deepvariant-1.9.0.sif','/opt/deepvariant/bin/run_deepvariant','--helpfull')]
    if tool=='strelka':
        mode='Germline' if plan['options']['mode']=='germline' else 'Somatic'
        guides[tool]=[(f'configureStrelka{mode}Workflow.py','--help')]
    lines=[]
    for guide in guides[tool]:
        try:
            proc=subprocess.run(command(plan['conda'],plan['prefix'],*guide),stdin=subprocess.DEVNULL,
                                stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,errors='replace',timeout=60)
            lines.extend(proc.stdout.splitlines())
        except (OSError,subprocess.TimeoutExpired) as exc:
            lines.append(str(exc))
    return lines or ['У программы нет отдельного справочного вывода.']


def show_pages(lines):
    size = shutil.get_terminal_size()
    wrapped = [row for line in lines for row in textwrap.wrap(line, width=max(30,size.columns-2),
                                                               replace_whitespace=False, drop_whitespace=False)]
    height = max(5,size.lines-4) if sys.stdin.isatty() else max(1,len(wrapped))
    for offset in range(0,len(wrapped),height):
        print('\n'.join(wrapped[offset:offset+height]), flush=True)
        if offset+height < len(wrapped): answer('Enter — следующие параметры, q — отмена')


def confirm(plan, *, window=None):
    if window:
        lines = preview(plan)
        while True:
            choice = window.read('[1] Запустить   [h] Справка программы   [0] Отмена', details=lines).strip().lower()
            if choice == '1': return
            if choice != 'h': raise Cancelled()
            if window.read('Enter — вернуться к параметрам', details=help_lines(plan)).strip().lower() == 'q':
                raise Cancelled()
    show_pages(preview(plan))
    while True:
        choice=answer('[1] Запустить   [h] Параметры и значения по умолчанию из справки программы   [0] Отмена')
        if choice=='1': return
        if choice.lower()!='h': raise Cancelled()
        show_pages(help_lines(plan))


def prepare(args, window=None):
    project, base, tool = args.project.resolve(strict=True), args.invocation, args.tool
    ask = partial(answer, window=window)
    pick = partial(pick_file, ask=ask)
    if not window: print('\nVariant Calling. Enter принимает предложенное значение, q возвращает в меню.')
    opts = options(tool, ask=ask)
    somatic = opts.get('mode') == 'somatic'
    inputs = {'bam':pick('BAM нормы' if somatic else 'BAM образца', bams(project), base, project)}
    if somatic:
        inputs['tumor'] = pick('BAM опухоли', bams(project), base, project)
    refs = [p for d in ('FASTA','Fasta','fasta') for p in (project/d).rglob('*')
            if p.is_file() and p.suffix.lower() in ('.fa','.fna','.fsa','.fasta')]
    inputs['reference'] = pick('Референс FASTA для этого BAM', refs, base, project)
    bed = ask('BED с областями анализа'+(' (обязателен)' if tool=='vardict-java' else ' (Enter — весь референс)'))
    if bed: inputs['targets'] = local_file(bed, base)
    if tool == 'clair3':
        models = Path(args.prefix)/'bin/models'
        notice = 'Доступные модели: '+', '.join(sorted(p.name for p in models.glob('*') if p.is_dir()))
        default = str(models/opts['platform']) if (models/opts['platform']).is_dir() else ''
        selected = ask('Каталог модели для выбранной платформы', default, notice=notice)
        model = (base/Path(selected).expanduser()).resolve(strict=True) if selected else None
        require(model and model.is_dir(), 'Нужен каталог модели Clair3')
        opts['model_path'] = str(model)
    plan = make_plan(project, args.conda, args.prefix, args.sam_prefix, tool, opts, inputs)
    try:
        confirm(plan, window=window)
    except EOFError:
        raise Cancelled()
    atomic(args.plan, encoded(plan, True))


def reference_sizes(work, plan):
    contigs = {}
    with (work/'ref.fa.fai').open(encoding='utf-8') as f:
        for line in f:
            name, length, *_ = line.rstrip('\n').split('\t')
            require(name not in contigs and int(length)>0, 'Некорректный индекс FASTA')
            contigs[name] = int(length)
    for head in plan['headers'].values():
        for name, length in head['contigs'].items():
            require(contigs.get(name)==length, 'BAM и FASTA расходятся по имени или длине контига '+name)
    if plan['tool']=='speedseq':
        require(all(re.fullmatch(r'[A-Za-z0-9_.-]+', name) for name in contigs),
                'SpeedSeq не поддерживает специальные символы в именах этих контигов')
    return contigs


def prepare_bed(work, source, sizes, tool):
    opener = gzip.open if source.lower().endswith('.gz') else open
    count = 0
    last_chrom=None; last_left=-1; completed=set()
    with opener(source,'rt',encoding='utf-8') as src, (work/'targets.bed').open('x',encoding='utf-8') as dst:
        for n, line in enumerate(src, 1):
            if not line.strip() or line.startswith(('#','track ','browser ')): continue
            fields = line.rstrip('\r\n').split('\t')
            require(len(fields)>=3, f'Строка {n} BED требует минимум 3 столбца')
            chrom, left, right = fields[:3]
            require(chrom in sizes and left.isdecimal() and right.isdecimal() and
                    0 <= int(left) < int(right) <= sizes[chrom], f'Неверный интервал BED в строке {n}')
            if tool=='strelka':
                if chrom!=last_chrom:
                    require(chrom not in completed,f'Разрозненные блоки BED для {chrom} в строке {n}')
                    completed.add(chrom); last_chrom=chrom; last_left=-1
                require(int(left)>=last_left,f'Интервалы BED не отсортированы в строке {n}')
                last_left=int(left)
            row = [chrom,left,right]
            if tool=='vardict-java': row += [fields[3] if len(fields)>3 and fields[3] else f'region_{n}']
            dst.write('\t'.join(row)+'\n')
            count += 1
    require(count>0, 'BED не содержит интервалов')
    result={'count':count}
    if count==1: result['single']=[chrom,int(left),int(right)]
    return result


class Runner:
    def __init__(self, directory):
        self.work = directory/'work'
        self.log = directory/'execution.log'
        self.commands = []
        self.children = []
        self.interrupted = False

    def stop(self, *_):
        self.interrupted = True
        for proc in self.children:
            try: os.killpg(proc.pid, signal.SIGTERM)
            except ProcessLookupError: pass

    def check(self):
        if self.interrupted: raise Cancelled()

    def run(self, st, *, progress=None):
        self.check()
        record = dict(**st, started_at=now(), exit_codes=[])
        self.commands.append(record)
        self.children = []
        measured=monitor.folder() is not None
        watchers=[]
        diagnosis=None
        def status(p):
            return p.returncode if measured else p.poll()
        try:
            with ExitStack() as stack:
                log = stack.enter_context(self.log.open('ab'))
                log.write(('\n'+st['label']+'\n'+' | '.join(shlex.join(c) for c in st['pipeline'])+'\n').encode())
                log.flush()
                dst = stack.enter_context((self.work/st['stdout']).open('xb')) if st['stdout'] else log
                prev = None
                before=monitor_memory.memory_sample()
                for i,argv in enumerate(st['pipeline']):
                    self.check()
                    started=monitor.clock() if measured else None
                    p = subprocess.Popen(argv, cwd=self.work, stdin=prev or subprocess.DEVNULL,
                                         stdout=dst if i==len(st['pipeline'])-1 else subprocess.PIPE,
                                         stderr=log,start_new_session=True)
                    self.children.append(p)
                    if measured: watchers.append(monitor.ExitMeasurement(p,started))
                    if prev: prev.close()
                    prev = p.stdout
                while True:
                    self.check()
                    codes=[status(p) for p in self.children]
                    if None not in codes or any(code not in (0,None) for code in codes): break
                    if progress is not None: progress()
                    time.sleep(.1)
                # Exclude any SIGKILL we issue ourselves to clean up the rest of the pipe.
                for code in codes:
                    diagnosis=monitor_memory.kill_diagnosis(code,before,cancelled=self.interrupted)
                    if diagnosis: break
        finally:
            for p in self.children:
                if status(p) is None:
                    try: os.killpg(p.pid,signal.SIGTERM)
                    except ProcessLookupError: pass
            for i,p in enumerate(self.children):
                try:
                    if measured:
                        watchers[i].thread.join(3)
                        if watchers[i].thread.is_alive(): raise subprocess.TimeoutExpired(p.args,3)
                    else: p.wait(timeout=3)
                except subprocess.TimeoutExpired:
                    try: os.killpg(p.pid,signal.SIGKILL)
                    except ProcessLookupError: pass
                    if measured: watchers[i].thread.join()
                    else: p.wait()
                if p.stdout: p.stdout.close()
            details={'memory_diagnosis':diagnosis} if diagnosis and not self.interrupted else {}
            record.update(finished_at=now(), exit_codes=[p.returncode for p in self.children], **details)
            if measured:
                monitor.command(st['label'],st['pipeline'],self.work,[w.data for w in watchers],
                                self.work/st['stdout'] if st['stdout'] else self.log,self.log,**details)
            self.children=[]
            atomic(self.work.parent/'commands.json', encoded(self.commands, True))
        self.check()
        error=st['label']+': коды '+str(record['exit_codes'])
        if diagnosis: error+=' · '+diagnosis['message']
        require(record['exit_codes']==[0]*len(st['pipeline']), error)


def verify_vcf(path, contigs):
    from .vcf_spectrum import record_class
    opener = gzip.open if path.name.endswith('.gz') else open
    samples, columns, records = [], None, 0
    classes = {}
    with opener(path,'rt',encoding='utf-8') as f:
        require(re.fullmatch(r'##fileformat=VCFv4\.\d+',f.readline().rstrip()), 'Неверный заголовок VCF: '+str(path))
        for line in f:
            if line.startswith('##') and columns is None: continue
            fields = line.rstrip('\r\n').split('\t')
            if columns is None:
                require(fields[:8]==['#CHROM','POS','ID','REF','ALT','QUAL','FILTER','INFO'] and
                        (len(fields)==8 or len(fields)>=10 and fields[8]=='FORMAT'), 'Неверная строка #CHROM')
                samples, columns = fields[9:],len(fields)
            else:
                require(len(fields)==columns and fields[0] in contigs and fields[1].isdecimal() and
                        0<int(fields[1])<=contigs[fields[0]] and all(fields[3:5]), 'Повреждённая запись VCF')
                records += 1
                category = record_class(fields[3], fields[4])
                classes[category] = classes.get(category, 0) + 1
    require(columns is not None,'В VCF отсутствует #CHROM')
    return {'records': records, 'samples': samples, 'variant_classes': classes}


def execute(path, plan_file):
    c,h = context(path)
    plan = read_json(plan_file)
    d = Path(plan['directory'])
    require(d.parent == h.root/'VariantCalling' and not d.parent.is_symlink() and
            plan['project']==str(h.root), 'План другого проекта')
    prep, calls, products = planned_steps(plan)
    require((prep,calls,products)==(plan['prepare'],plan['calling'],plan['products']), 'Команды плана изменены')
    work = d/'work'
    d.mkdir(parents=True,exist_ok=False)
    if monitor.folder(): monitor.event('watch',path=str(d))
    work.mkdir()
    frozen = d/'plan.json'
    atomic(frozen,encoded(plan,True))
    runner = Runner(d)
    runner.log.touch()
    prior = {sig:signal.signal(sig,runner.stop) for sig in (signal.SIGINT,signal.SIGTERM)}
    step,started = uid(),time.monotonic()
    ex = dict(argv=[sys.executable,'-I','-m','ngsme_history.calling','execute','--context',str(path),'--plan',str(frozen)],
              tool_name=plan['tool'],tool_version=plan['tool_version'],
              cwd={'type':'project_relative','path':work.relative_to(h.root).as_posix()},
              started_at=now(),finished_at=None,exit_code=None,log_artifact_ids=[],environment_artifact_id=None)
    aids = [register(h,c,artifact(h.root,frozen,kind='variant.plan'))]
    existing = h.read()[0].artifacts.values()
    rc,reason,status = 3,'','failed'
    results = {}
    call_regions = None
    clair_alias = None
    try:
        # Use the mapping output's existing artifact ID when its path and digest match.
        input_error = None
        try:
            for role,filename in plan['inputs'].items():
                runner.check()
                require(Path(filename).is_file(), 'Вход недоступен: '+filename)
                require(signature(filename)==plan['signatures'][role], 'Вход изменился: '+filename)
                item = artifact(h.root,filename,kind='variant.input.'+role)
                old = next((a for a in existing if a['location']==item['location'] and a['sha256']==item['sha256']),None)
                aids.append(old['artifact_id'] if old else register(h,c,item))
        except (OSError,HistoryError,Cancelled) as exc:
            input_error = exc
        emit(h,c,'step.started',dict(step_key='variants.call',sample_id=plan['sample_id'],input_artifact_ids=aids,
             input_dataset_ids=[],depends_on_step_ids=c.get('cycle_dependencies',[]) if c.get('genome') else [],retry_of=None,planned_execution=ex),step)
        c['variant_calling']=True
        save(path,c)
        try:
            if input_error is not None: raise input_error
            runner.check()
            def check_inputs():
                for role,filename in plan['inputs'].items():
                    require(signature(filename)==plan['signatures'][role], 'Вход изменился: '+filename)
            check_inputs()
            aliases = {'bam':'reads.bam','bam_index':'reads.bam.bai','reference':'ref.fa','fai':'ref.fa.fai',
                       'tumor':'tumor.bam','tumor_index':'tumor.bam.bai'}
            for role,name in aliases.items():
                if role in plan['inputs']: (work/name).symlink_to(plan['inputs'][role])
            if plan['tool']=='clair3':
                alias = clair_workspace(plan)
                alias.symlink_to(work, target_is_directory=True)
                clair_alias = alias
                (work/'model').symlink_to(plan['options']['model_path'], target_is_directory=True)
            if plan['tool']=='varscan':
                (work/'sample.txt').write_text(plan['sample_id']+'\n', encoding='utf-8')
            if plan['tool']=='speedseq':
                # Use safe relative executable names even if the Conda prefix contains spaces.
                bins = {'FREEBAYES':'freebayes','VAWK':'vawk','BGZIP':'bgzip','TABIX':'tabix',
                        'SAMBAMBA':'sambamba','PARALLEL':'parallel'}
                for name in bins.values(): (work/name).symlink_to(Path(plan['prefix'])/'bin'/name)
                (work/'speedseq.config').write_text(''.join(f'{k}=./{v}\n' for k,v in bins.items()))
            for st in prep: runner.run(st)
            sizes = reference_sizes(work,plan)
            if 'targets' in plan['inputs']:
                call_regions=prepare_bed(work,plan['inputs']['targets'],sizes,plan['tool'])
            for st in calls: runner.run(st)
            check_inputs()
            staging = d/'.results'
            staging.mkdir()
            for src,name in products.items():
                runner.check()
                results[name] = verify_vcf(work/src,sizes)
                os.link(work/src,staging/name)
                for ext in ('.tbi','.csi'):
                    index=work/(src+ext)
                    if index.is_file(): os.link(index,staging/(name+ext))
            runner.check()
            staging.rename(d/'results')
            rc,status,reason = 0,'succeeded','VCF проверен'
        except (Cancelled,KeyboardInterrupt):
            rc,status,reason = 130,'cancelled','Прервано пользователем'
        except (OSError,ValueError,HistoryError,EOFError,subprocess.SubprocessError) as exc:
            reason = str(exc)
        cleanup_error = None
        if rc: results = {}
        else:
            try: shutil.rmtree(work)
            except OSError as exc: cleanup_error = str(exc)
        report=dict(status=status,exit_code=rc,reason=reason,tool=plan['tool'],sample=plan['sample_id'],
                    bam_samples={role:header['sample'] for role,header in plan['headers'].items()},
                    results=results,call_regions=call_regions,commands='commands.json' if (d/'commands.json').exists() else None,
                    cleanup_error=cleanup_error,plan='plan.json',log='execution.log')
        atomic(d/'report.json',encoded(report,True))
        files=[(d/'report.json','variant.report'),(runner.log,'execution.log')]
        if (d/'commands.json').exists(): files.append((d/'commands.json','execution.commands'))
        if not rc:
            files += [(f,'variant.vcf' if f.name in results else 'variant.index') for f in sorted((d/'results').iterdir())]
        arts=[artifact(h.root,f,kind=kind,producer=step) for f,kind in files]
        ex.update(finished_at=now(),exit_code=rc,log_artifact_ids=[a['artifact_id'] for a in arts if a['kind']=='execution.log'])
        emit(h,c,'step.finished',dict(status=status,reason=reason,execution=ex,duration_seconds=time.monotonic()-started,
             output_artifacts=arts,result=None,error=dict(code='CALLING_'+status.upper(),message=reason,details={}) if rc else None,
             extensions={'ngsme.variant_counts':{n:v['records'] for n,v in results.items()},
                         'ngsme.variant_classes':{n:v['variant_classes'] for n,v in results.items()}}),step)
        c.update(run_status=status,selected_artifact_ids=[a['artifact_id'] for a in arts if a['kind']=='variant.vcf'])
        if c.get('genome') and not rc: c['cycle_dependencies']=[step]
        save(path,c)
        if rc: print(reason,file=sys.stderr)
        print(d/('report.json' if rc else 'results'))
        return rc
    finally:
        if clair_alias is not None: clair_alias.unlink(missing_ok=True)
        for sig,previous in prior.items(): signal.signal(sig,previous)


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    actions=p.add_subparsers(dest='action',required=True)
    ui=actions.add_parser('prepare')
    ui.add_argument('--window', action='store_true', help='Использовать окно NGSMe')
    for name in ('project','invocation','prefix','sam-prefix','conda','plan'):
        ui.add_argument('--'+name,type=Path,required=True)
    ui.add_argument('--tool',choices=FIELDS,required=True)
    run=actions.add_parser('execute')
    for name in ('context','plan'): run.add_argument('--'+name,type=Path,required=True)
    args=p.parse_args(argv)
    try:
        if args.action=='prepare':
            window=WizardWindow.open(args.window,'VARIANT CALLING — '+args.tool)
            with window.input_mode() if window else nullcontext():
                prepare(args,window)
            return 0
        return execute(args.context,args.plan)
    except (Cancelled,KeyboardInterrupt): return 2
    except (HistoryError,OSError,ValueError,EOFError,KeyError,subprocess.SubprocessError) as exc:
        print(str(exc),file=sys.stderr); return 3


if __name__=='__main__':
    sys.exit(main())
