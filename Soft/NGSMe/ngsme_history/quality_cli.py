"""Interactive project quality actions. All native tools use the same stages as the genome cycle."""
import argparse
from contextlib import nullcontext
from functools import partial
from pathlib import Path
import os
import re
import sys

from fastqc_analyzer.quality import text_report
from . import bridge,calling,cycle
from .io import local_path,read_json
from .java_runtime import JavaMemoryError
from .quality_resources import candidates,resources
from .quality_run import QualityRun,link_or_copy,multiqc_table
from .resource_manager import ResourceError
from .validation import HistoryError, require
from .wizard_window import WizardWindow


def _optional_record(path):
    try:
        value = read_json(path)
    except (OSError, HistoryError):
        return {}
    return value if isinstance(value, dict) else {}


def _read_label(roles, roots):
    if isinstance(roles, dict):
        for role in ('R1', 'SE', 'R2'):
            value = roles.get(role)
            if isinstance(value, dict):
                value = value.get('path')
            if isinstance(value, str) and value:
                path = Path(value)
                if not path.name or '..' in path.parts:
                    continue
                for raw in roots:
                    if raw in path.parents:
                        return path.relative_to(raw)
                if 'FastQ' in path.parts[:-1]:
                    return Path(*path.parts[path.parts.index('FastQ') + 1:])
                return Path(path.name) if path.is_absolute() else path


def _report_history(folder):
    for parent in (folder, *folder.parents):
        if parent.name == 'reports' and parent.parent.parent.name == 'Results':
            candidate, tracked = parent/'Mapping/genome-plan.json', parent/'Reads'
            project = parent.parents[2]
        elif parent.parent.name == 'runs':
            candidate, tracked = parent/'genome-plan.json', parent/'qc'
            project = parent.parent.parent
        else:
            continue
        plan = _optional_record(candidate)
        roots = [project/'FastQ']
        if isinstance(plan.get('project'), str) and plan['project']:
            roots.append(Path(plan['project'])/'FastQ')
        jobs = plan.get('jobs')
        labels = {}
        if isinstance(jobs, list):
            for job in jobs:
                if isinstance(job, dict) and isinstance(job.get('id'), str):
                    labels[job['id']] = _read_label(job.get('roles'), roots)
        return tracked, roots, labels
    return None, [], {}


def _recorded_read(branch, roots):
    return (_read_label(_optional_record(branch/'counts.json').get('files'), roots)
            or _read_label(_optional_record(branch/'dataset.json').get('roles'), roots))


def report_groups(folder):
    groups = {}
    historical = []
    report_root, roots, planned = _report_history(folder)
    labels = {}
    for directory,dirs,files in os.walk(folder):
        dirs[:]=sorted(d for d in dirs if not d.startswith('.') and d not in ('sources','inputs','MultiQC')
                       and not (d.startswith('multiqc') and d.endswith('_data')))
        picks=[Path(directory)/n for n in sorted(files) if n.endswith(('_fastqc.zip','_metrics.txt','.table','.cutadapt.json'))
               or n in ('genome_results.txt','fastp.json')]
        if not picks:
            continue
        current = Path(directory)
        parts = current.relative_to(report_root).parts if report_root in current.parents else ()
        if len(parts) < 2 or not re.fullmatch(r'J[0-9]{4,}', parts[0]) or parts[1] not in ('baseline','main','education'):
            groups[str(current.relative_to(folder))] = picks
            continue
        lane, phase, *rest = parts
        if (lane, phase) not in labels:
            labels[lane, phase] = _recorded_read(report_root/lane/'baseline', roots) or planned.get(lane)
            if not labels[lane, phase] and phase != 'baseline':
                source = _recorded_read(report_root/lane/phase, roots)
                labels[lane, phase] = Path(source.name) if source else None
        source = labels[lane, phase]
        if source:
            historical.append((Path('FastQ')/source/phase/Path(*rest), picks))
        else:
            for path in picks:
                historical.append((Path('FastQ')/path.name/phase/Path(*rest), [path]))
    # Preserve ordinary paths verbatim. Some old runs only retain identical
    # archive names from different lanes; assign each its own MultiQC directory.
    for label, paths in historical:
        key = str(label)
        index = 1
        while key in groups:
            index += 1
            key = f'{label} ({index})'
        groups[key] = paths
    return groups


def select_scope(project,base,*,ask=calling.answer):
    options=[p for p in [project/'FastQC',*sorted((project/'Results').glob('*/reports')),
                          *sorted((project/'Quality').glob('*'))] if p.is_dir()]
    value=ask('Каталог отчётов одного запуска для MultiQC — номер или путь','1' if len(options)==1 else '',
              choices=[p.relative_to(project) for p in options])
    if value.isdecimal() and 1<=int(value)<=len(options): return options[int(value)-1]
    require(value,'Нужен каталог отчётов')
    folder=(base/value).resolve(strict=True)
    require(folder.is_dir(),'Нужен каталог отчётов')
    return folder


def run(args, window=None):
    c,h=bridge.context(args.context)
    root=h.root
    name=args.name
    ask=partial(calling.answer,window=window)
    pick=partial(calling.pick_file,ask=ask)
    tools={key:dict(prefix=prefix,executable=str(Path(prefix)/'bin'/exe),version=version)
           for key,prefix,exe,version in args.tool}
    folder=local_path(root,'Quality')/c['run_id']
    require(not (root/'Quality').is_symlink(),'Quality должен находиться в проекте')
    inputs=[]; outputs=[]
    if name=='multiqc':
        c['sample_id']=None
        scope=select_scope(root,args.invocation,ask=ask)
        groups=report_groups(scope)
        require(groups,'В указанной папке нет поддерживаемых исходных отчётов')
        notice=f'Отчётов для MultiQC: {sum(map(len,groups.values()))}'
    else:
        bam=pick('Входной BAM по координатам (BAM, Results, FASTA или другой путь)',calling.bams(root),args.invocation,root)
        hdr=calling.bam_header(args.conda,tools['samtools']['prefix'],bam)
        require(hdr['sort_order']=='coordinate','Нужен BAM с сортировкой по координатам')
        if hdr['sample']: c['sample_id']=hdr['sample']
        notice='Образец: '+(hdr['sample'] or 'не указан в BAM')
    if name=='gatk4':
        refs=[p for n in ('FASTA','Fasta','fasta') for p in (root/n).rglob('*') if p.is_file() and p.suffix.lower() in ('.fa','.fna','.fasta','.fsa')]
        ref=pick('Референс BAM',refs,args.invocation,root,notice=notice)
        sites=[]
        while True:
            sites.append(str(pick('VCF известных вариантов',candidates(root),args.invocation,root)))
            if ask('Добавить ещё VCF? (1 — да, 0 — нет)','0')!='1': break
        sites=resources(root,args.invocation,{'known_sites':sites},ref,tools['samtools']['executable'])
    if ask('Запустить выбранную программу? (1 — да, 0 — отмена)','1',notice=notice)!='1': raise calling.Cancelled()
    if window: window.paint('Выполняется '+name+'…', notice=notice, running=True)
    def notify(message):
        window.paint('Выполняется '+name+'…', notice=message, running=True)
    work=QualityRun(args.context,folder,tools,args.conda,notify=notify if window else None)
    summary=[]
    c.update(run_directory=str(folder),cycle_dependencies=[],run_status='failed')
    bridge.save(args.context,c)
    if name=='qualimap':
        q=work.qualimap(bam); inputs=[('qualimap',q/'genome_results.txt')]
        summary.append('HTML: '+str(q/'qualimapReport.html'))
    elif name=='picard':
        marked,index,metrics=work.mark(bam);outputs=[marked,index];inputs=[('markduplicates',metrics)]
    elif name=='gatk4':
        calibrated,index,table=work.recalibrate(bam,ref,sites);outputs=[calibrated,index];inputs=[('bqsr',table)]
    else:
        q=work.multiqc(groups);inputs=[('multiqc',multiqc_table(q))]
        summary.append('HTML: '+str(q/'multiqc_report.html'))
    result=work.analyze(inputs)
    cycle.start_step(args.context,'quality.publish',[result,*outputs])
    files=[]
    for source in [result,*outputs]:
        dest=folder/source.name
        link_or_copy(source,dest);files.append(dest)
    event=cycle.finish_step(args.context,'succeeded','Результаты оценки качества опубликованы',files)
    c,h=bridge.context(args.context)
    c.update(run_status='succeeded',selected_artifact_ids=[a['artifact_id'] for a in event['payload']['output_artifacts']])
    bridge.save(args.context,c)
    summary.extend(text_report(read_json(result)).splitlines())
    summary.append('Результаты: '+str(folder))
    print('\n'.join(summary),file=sys.stderr if window else sys.stdout)
    if window:
        try:
            window.read('Оценка завершена. Enter — вернуться в меню.', details=summary)
        except (EOFError, KeyboardInterrupt):
            pass  # Analysis and its history have already been committed.


def stopped(context,status,reason):
    c,h=bridge.context(context)
    completed=h.read()[0].finished.values()
    if c.get('cycle_active') or not any(e['run_id']==c['run_id'] and e['payload']['status']==status for e in completed):
        if not c.get('cycle_active'): cycle.start_step(context,'qc.prepare')
        error={'code':'QC_FAILED','message':reason,'details':{}} if status=='failed' else None
        cycle.finish_step(context,status,reason,error=error)
    c,_=bridge.context(context)
    c['run_status']=status
    bridge.save(context,c)


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('name',choices=('qualimap','picard','gatk4','multiqc'))
    p.add_argument('--context',type=Path,required=True)
    p.add_argument('--conda',required=True)
    p.add_argument('--invocation',type=Path,required=True)
    p.add_argument('--tool',nargs=4,action='append',required=True)
    p.add_argument('--window',action='store_true',help='Использовать окно NGSMe')
    a=p.parse_args(argv)
    window=None
    try:
        window=WizardWindow.open(a.window,'ОЦЕНКА КАЧЕСТВА — '+a.name)
        with window.input_mode() if window else nullcontext():
            run(a,window)
        return 0
    except (calling.Cancelled,KeyboardInterrupt):
        stopped(a.context,'cancelled','Отменено пользователем');return 130
    except Exception as exc:
        stopped(a.context,'failed',str(exc) or type(exc).__name__)
        if window and isinstance(exc, (ResourceError, JavaMemoryError)):
            try:
                window.read('Оценка остановлена. Enter — вернуться в меню.', details=[str(exc)])
            except (EOFError, KeyboardInterrupt):
                pass
        print('Оценка качества: '+str(exc),file=sys.stderr);return 3


if __name__=='__main__': sys.exit(main())
