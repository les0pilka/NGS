"""Plan, history and noninteractive mapping/calling bridge for full cycle v2."""
import argparse
import copy
from contextlib import nullcontext
from functools import partial
import json
from pathlib import Path
import subprocess
import sys

from . import bridge, calling, cycle, genome_plan, mapme_adapter
from .caller_profiles import FIELDS
from .genome_mapping import MappingRun
from .mapping import HISAT_BASE_CHANGES
from .mapping_selection import read_names
from .quality_run import QualityRun,multiqc_table
from .cycle_results import fastqc_groups, mapme_reports, multiqc_input_groups, native_report_groups, publish
from .io import atomic, digest, encoded, read_json
from .validation import HistoryError, require
from .writer import artifact, uid
from .wizard_window import WizardWindow
from fastqc_analyzer.variants import TRIMMERS
from fastqc_analyzer.errors import AnalyzerError


def choose(label, items, *, ask=calling.answer, notice=''):
    while True:
        v = ask(label, choices=items, notice=notice)
        if v in items: return v
        if v.isdecimal() and 1 <= int(v) <= len(items): return items[int(v)-1]
        if v == '0': raise calling.Cancelled()
        notice = 'Выберите номер или название из списка.'


def wizard(project, base, dest, window=None):
    ask = partial(calling.answer, window=window)
    select = partial(choose, ask=ask)
    pick = partial(calling.pick_file, ask=ask)
    trimmer=select('Триммер', list(TRIMMERS), notice='Все файлы относятся к одному биологическому образцу. q — отмена.')
    mapper=select('Картировщик',list(genome_plan.PROFILES))
    caller=select('Коллер',list(FIELDS), notice=mapme_adapter.WARNING if mapper == 'mapme' else '')
    cfg=dict(schema_version='2.0.0',trimmer=trimmer,mapper=mapper,caller=caller)
    cfg['sample_id']=ask('Общий идентификатор образца (SM)',project.name)
    cfg['mode']='pe' if mapper == 'mapme' else ask('Разметка FASTQ (auto / pe / se)','auto')
    jobs=genome_plan.raw_jobs(project,cfg['mode'])
    refs=[p for name in ('FASTA','Fasta','fasta') for p in (project/name).rglob('*')
          if p.is_file() and p.suffix.lower() in ('.fa','.fasta','.fsa','.fna')]
    cfg['reference']=str(pick('Общий референс FASTA',refs,base,project,notice=f'Обнаружено наборов прочтений: {len(jobs)}'))
    from .quality_resources import candidates
    cfg['bqsr']=select(
        'Перекалибровка качеств GATK (required — выполнить, skip — явно пропустить)', ['required','skip'])
    if cfg['bqsr']=='required':
        sites=candidates(project)
        picked=[]
        while True:
            selected=pick('VCF известных вариантов для этой сборки',sites,base,project)
            if str(selected) not in picked: picked.append(str(selected))
            if select('Добавить ещё один VCF known-sites?',['Нет','Да'])=='Нет': break
        cfg['known_sites']=picked
    if len(jobs)>1:
        if select('Все дорожки принадлежат одной физической библиотеке?',['Да','Нет'])=='Нет':
            cfg['read_libraries']={j['id']:ask('Библиотека для '+read_names(j['roles'],project/'FastQ')) for j in jobs}
    if mapper == 'mapme':
        cfg.update(platform='illumina', library='dna')
    else:
        cfg['platform']=ask('Платформа: illumina / ont / pacbio-hifi / pacbio-clr','illumina').lower()
        cfg['library']=ask('Библиотека: dna / rna','dna').lower()
    md=ask('JSON метаданных эксперимента и адаптеров (Enter — стандартный профиль)')
    cfg['metadata']=genome_plan.file_at(base,md) if md else {'study_type':ask('Тип исследования','WGS' if cfg['library']=='dna' else 'RNA-seq')}
    rules=ask('JSON порогов FastQC Analyzer (Enter — стандартные)')
    if rules: cfg['config']=genome_plan.file_at(base,rules)
    minimum=ask('Минимальная длина после триммирования (Enter — предложенная Analyzer)')
    if minimum: cfg['minimum_length']=int(minimum)
    opts={}
    if mapper=='seqmap':
        opts['indels']=int(ask('SeqMap: допустимая длина indel, 0 или 1','0'))
        model=ask('Модель MAPQ (Enter — встроенная GRCh38 PE148 для выбранного режима)')
        if model: cfg['mapq_model']=genome_plan.file_at(base,model)
    elif mapper in ('minimap2','graphmap'):
        preset=ask('Preset '+mapper+' (Enter — по платформе и библиотеке)')
        if preset: opts['preset']=preset
    elif mapper in ('hisat2','hisat-3n'):
        if mapper == 'hisat-3n':
            modes = {
                'Конверсия подтверждена — выбрать замену для HISAT-3N': 'confirmed',
                'Конверсию не проводили — картировать обычным HISAT2': 'none',
                'Сведения о конверсии отсутствуют — картировать обычным HISAT2': 'unknown',
            }
            choice = select('Что известно о конверсии оснований при подготовке библиотеки?', list(modes),
                            notice='Обычный HISAT2 использует четыре основания. '
                                   'Если протокол неизвестен, можно нажать q и уточнить его перед запуском.')
            opts['conversion_status'] = modes[choice]
            if modes[choice] == 'confirmed':
                opts['base_change'] = select('Какая замена указана в протоколе библиотеки?',
                                             list(HISAT_BASE_CHANGES))
        opts['strandness']=ask('Ориентация RNA-библиотеки','unstranded')
    elif mapper=='nextgenmap': opts['min_identity']=float(ask('Минимальная доля идентичности','0.65'))
    elif mapper=='bwa':
        value=ask('BWA aln: число ошибок или допустимая доля (-n)','0.04')
        opts.update(max_diff=int(value) if value.isdecimal() else float(value),
                    seed_length=int(ask('Длина затравки (-l)','32')))
    cfg['mapping_options']=opts
    cfg['calling_options']=calling.options(caller, ask=ask)
    if caller=='clair3':
        model=ask('Каталог модели Clair3 (Enter — установленная модель платформы)')
        if model: cfg['calling_options']['model_path']=str((base/model).resolve(strict=True))
    if cfg['calling_options'].get('mode')=='somatic':
        cfg['normal_bam']=str(pick('BAM нормы (FASTQ проекта — опухоль)',calling.bams(project),base,project))
    bed=ask('BED областей коллинга'+(' (обязателен)' if caller=='vardict-java' else ' (Enter — весь референс)'))
    if bed: cfg['targets']=genome_plan.file_at(base,bed)
    limits={}
    for key,label in [('cpu','Общий предел CPU'),('memory_mb','Предел RAM в МиБ'),('max_jobs','Максимум одновременных файлов/пар'),
                      ('max_threads','Максимум потоков картировщика на задание')]:
        if mapper == 'mapme' and key == 'max_jobs':
            continue  # This planner sequences lanes and gives their threads to one adaptive process.
        limit=ask(label+' (Enter — автоматически)')
        if limit: limits[key]=int(limit)
    cfg['resources']=limits
    choice=select('Экономить место? После проверки слияния будут удаляться BAM частей, после итоговой сборки BAM — временный индекс картировщика.',['Да','Нет'])
    cfg['save_space']=choice=='Да'
    atomic(dest,encoded(cfg,True))


def freeze(args):
    plan=genome_plan.prepare(args.config,args.project,read_json(args.tools),args.conda)
    genome_plan.validate_mapper_version(plan)
    plan.update(plan_id=uid(),ngsme_version='0.6.5-post1',templates={})
    for job in plan['jobs']:
        mode=job['mode']
        if mode in plan['templates']: continue
        work=args.output.parent
        tools={key:plan['tools'][key] for key in (plan['trimmer'],'fastqc')}
        cycle.write(work/'qc-tools.json',tools)
        config=dict(plan['qc'],schema_version='1.0.0',trimmer=plan['trimmer'],mode=mode,source='fastq',
                    roles=job['roles'],education_policy='off')
        config_path=work/f'qc-{mode}-config.json'
        cycle.write(config_path,config)
        template=cycle.prepare(config_path,args.project,args.project.parent.parent,work/'qc-tools.json',work/f'qc-{mode}-plan.json')
        plan['templates'][mode]=template
    cycle.write(args.output,plan)


def preview(plan):
    genome_plan.validate_mapper_version(plan)
    print('ПОЛНЫЙ ЦИКЛ •',plan['sample_id'])
    if plan['mapper'] == 'mapme':
        print(f'MapMe {mapme_adapter.VERSION} · короткие пары Illumina DNA. Один общий индекс для всех дорожек. '
              'Алгоритм fm-seed-extend-anchored, восстановление второго конца orphan-only, '
              'выбор при равной оценке as-coordinate.')
        print('Модель библиотеки MapMe по умолчанию: ориентация FR, внешний размер фрагмента 0–1000 п. н. '
              'Для встроенной модели MAPQ выбран профиль CPU с затравкой 21 п. н., шагом 10 п. н., '
              'флангами 32 п. н. и пределом 16 вхождений затравки.')
        print(plan['mapq_warning'])
    if plan.get('requested_mapper', plan['mapper']) == 'hisat-3n':
        status = plan.get('conversion_status', 'specified')
        if status in ('none', 'unknown'):
            if status == 'none':
                print('По сведениям о библиотеке конверсию не проводили.')
            else:
                print('Сведения о конверсии отсутствуют. Если библиотека прошла конверсию, '
                      'обычное выравнивание может исказить картирование и вызов вариантов.')
            print('Выбрано четырёхбуквенное картирование HISAT2. '
                  'Индекс строит hisat2-build, прочтения картирует hisat2.')
        else:
            change = plan['profile']['options']['base_change'].replace(',', '→')
            provenance = 'По протоколу библиотеки' if status == 'confirmed' else 'По сохранённой конфигурации'
            print(f'{provenance} задана конверсия {change}. '
                  'Индекс строит hisat-3n-build, прочтения картирует hisat-3n.')
    base = Path(plan['project'])/'FastQ' if plan.get('project') else None
    for j in plan['jobs']: print(read_names(j['roles'],base))
    print('FastQC → Analyzer →',plan['trimmer'],'при необходимости →',plan['mapper'],'→ SAMtools → MarkDuplicates →',
          'BaseRecalibrator + ApplyBQSR →' if plan['known_sites'] else 'BQSR пропущен →',
          'Qualimap →',plan['caller'],'→ MultiQC → Analyzer → Results')
    for key in ('inputs','profile','known_sites','calling_options','resources','save_space'):
        value=plan[key]
        if key=='resources' and plan['mapper']=='seqmap':
            value={k:v for k,v in value.items() if k not in ('estimated_job_mb','seqmap_memory_mb',
                                                              'parallel_jobs','mapper_threads')}
            if 'seqmap_memory_mb' in plan['limits']:
                value['seqmap_memory_mb']=plan['limits']['seqmap_memory_mb']
        print(key, json.dumps(value,ensure_ascii=False))
    if plan['mapper']=='seqmap':
        print('После QC NGSMe рассчитает память и параллелизм SeqMap по числу и длинам выбранных прочтений.')
    print('Оценка нагрузки приблизительна. Слияние занимает один рабочий процесс. Полный план сохранён перед стартом.')
    print('BAM для коллера и Results сохраняет картированные записи. Доля картирования считается по всем прочтениям, переданным картировщику.')


def initialize(c,h,plan):
    root=h.root/'runs'/c['run_id']
    root.mkdir(parents=True,exist_ok=False)
    target=root/'genome-plan.json'
    cycle.write(target,plan)
    bridge.register(h,c,artifact(h.root,target,kind='run.plan'))
    c.update(genome=True,cycle=True,genome_root=str(root),genome_plan=str(target),run_directory=str(root),
             run_status='failed',cycle_dependencies=[],selected_artifact_ids=[],final_dataset_id=None)


def lane(path,index):
    c,h=bridge.context(path)
    plan=read_json(c['genome_plan']); j=plan['jobs'][index]
    files = read_names(j['roles'], h.root/'FastQ')
    print('FastQC · '+files, file=sys.stderr, flush=True)
    for filename in j['roles'].values():
        require(calling.signature(filename)==plan['signatures'][filename],
                'Состав или содержимое FASTQ изменилось после подтверждения: '+Path(filename).name)
    template=copy.deepcopy(plan['templates'][j['mode']])
    template.update(plan_id=uid(),ngsme_version=plan['ngsme_version'])
    template['input'].update(dataset_id=uid(),roles=j['roles'])
    folder=Path(c['genome_root'])/'qc'/j['id']
    cycle.initialize(c,h,template,folder)
    c.update(dataset_id=None,current_stats=None,analysis_output=None,genome_job=j['id'])
    bridge.save(path,c); print(folder)


def select(path):
    c,h=bridge.context(path); folder=Path(c['run_directory'])
    res=read_json(folder/'resolution.json')
    require(res['status'] in ('skip','run'),'Решение Analyzer заблокировано: '+' '.join(res['reasons']))
    sub='baseline' if res['status']=='skip' else 'main'
    manifest=read_json(folder/sub/'dataset.json'); stats=read_json(folder/sub/'counts.json')
    if sub=='main':
        post=read_json(folder/sub/'post/analysis/analysis.json')
        require(post['preprocessing_plan']['decision']!='INSUFFICIENT_DATA'
                and post['extensions']['ngsme.legacy']['analysis_context']['all_core_data_available'],
                'После триммирования недостаточно данных QC для автоматического выбора входов картирования')
    keys=['R1','R2'] if manifest['mode']=='pe' else ['SE']
    roles={k:manifest['roles'][k] for k in keys}
    reads=sum(stats['files'][k]['reads'] for k in keys)
    require(reads>0,'После подготовки не осталось прочтений для картирования')
    cycle.write(folder/'selected.json',dict(dataset_id=manifest['dataset_id'],roles=roles,read_count=reads,
                dependencies=c['cycle_dependencies'],trimmed=sub=='main',signatures={p:calling.signature(p) for p in roles.values()}))


def mapping_resources(plan, root, selected, cpu, ram):
    """Refresh this run's resource limits immediately before starting its mappers."""
    limits=dict(plan['limits'],max_jobs=plan['resources']['parallel_jobs'],max_threads=plan['resources']['mapper_threads'])
    evidence={}
    if plan['mapper']=='seqmap':
        from .seqmap_memory import selected_estimate
        estimate=selected_estimate(root/'qc',selected,plan['profile']['options'])
        explicit=limits.get('seqmap_memory_mb')
        limits['seqmap_memory_mb']=estimate['recommended_mb'] if explicit is None else explicit
        evidence=dict(seqmap_estimate=estimate,seqmap_budget_source='selected_qc' if explicit is None else 'configured')
    try:
        if plan['mapper']=='seqmap':
            require(limits['seqmap_memory_mb']>=estimate['minimum_mb'],
                    f"Лимит SeqMap {limits['seqmap_memory_mb']} МиБ на процесс слишком мал. По выбранным FASTQ "
                    f"нужно не менее {estimate['minimum_mb']} МиБ. Автоматический бюджет с запасом "
                    f"{estimate['recommended_mb']} МиБ. Пересоздайте план без seqmap_memory_mb или увеличьте лимит.")
        policy=genome_plan.schedule(plan['mapper'],len(plan['jobs']),Path(plan['inputs']['reference']).stat().st_size,
                                    limits,min(cpu,plan['resources']['cpu']),min(ram,plan['resources']['memory_mb']))
    except HistoryError as error:
        if evidence:
            directory=root/'mapping'
            try:
                directory.mkdir()
            except FileExistsError:
                pass  # Preserve evidence of the original attempt when a failed run is inspected again.
            else:
                cycle.write(directory/'resource-plan.json',dict(evidence,status='blocked',reason=str(error),limits=limits,
                            memory_mb=min(ram,plan['resources']['memory_mb'])))
        raise
    return dict(policy,**evidence)


def finish(path):
    c,h=bridge.context(path); plan=read_json(c['genome_plan']); root=Path(c['genome_root'])
    genome_plan.validate_mapper_version(plan)
    selected = {}
    for job in plan['jobs']:
        try:
            selected[job['id']] = read_json(root/'qc'/job['id']/'selected.json')
        except OSError as exc:
            files = read_names(job['roles'], h.root/'FastQ')
            raise HistoryError(f'{files}: не удалось прочитать результат подготовки FASTQ ({exc.strerror}).') from exc
    c.update(run_directory=str(root),run_status='failed',selected_artifact_ids=[],final_dataset_id=None,
             cycle_dependencies=sorted({sid for item in selected.values() for sid in item['dependencies']}))
    bridge.save(path,c)
    cycle.start_step(path,'reads.mapping_and_incremental_merge',[root/'genome-plan.json'],[s['dataset_id'] for s in selected.values()])
    mapping=MappingRun(root/'mapping',plan)
    try:
        for name,filename in plan['inputs'].items():
            require(calling.signature(filename)==plan['signatures'][filename],'Изменился вход: '+name)
        mapping.policy=mapping_resources(plan,root,selected,genome_plan.cpu_limit(),
                                        genome_plan.seqmap.memory_available_bytes()[0]//genome_plan.MIB)
        if plan['mapper']=='seqmap':
            policy=mapping.policy
            print(f"SeqMap — {policy['seqmap_memory_mb']} МиБ на процесс, одновременно пар: "
                  f"{policy['parallel_jobs']}, процессов SeqMap на пару: {policy['mapper_threads']}.",flush=True)
        bam=mapping.run(selected)
        cycle.finish_step(path,'succeeded','Все части и общий BAM проверены',
                          [bam,Path(str(bam)+'.bai'),bam.parent/'verification.json',mapping.timeline])
        c,h=bridge.context(path)
        c['initial_mapping_bam']=str(bam); bridge.save(path,c)
        require(read_json(bam.parent/'verification.json')['records']>0,
                'Все прочтения остались без выравнивания. Пустой BAM и статистика картирования сохранены. Коллинг невозможен.')
        for filename in [*plan['inputs'].values(),*plan['known_sites']]:
            require(calling.signature(filename)==plan['signatures'][filename],'Вход изменился во время картирования: '+filename)
        qc=QualityRun(path,root/'quality',plan['tools'],plan['conda'],plan['resources']['cpu'],plan['resources']['memory_mb'])
        print('MarkDuplicates: пометка дубликатов',flush=True)
        bam,_,metrics=qc.mark(bam)
        table=None
        if plan['known_sites']:
            print('BaseRecalibrator и ApplyBQSR: перекалибровка качеств',flush=True)
            bam,_,table=qc.recalibrate(bam,plan['inputs']['reference'],plan['known_sites'])
        elif plan.get('bqsr_skip_reason'): qc.skip_bqsr(plan['bqsr_skip_reason'])
        else: qc.skip_bqsr()
        print('Qualimap: оценка BAM для коллера',flush=True)
        qualimap=qc.qualimap(bam)
        call_inputs=dict(plan['inputs'])
        if 'normal_bam' in call_inputs: call_inputs.update(tumor=str(bam),bam=call_inputs.pop('normal_bam'))
        else: call_inputs['bam']=str(bam)
        tool=plan['caller']
        caller=calling.make_plan(h.root,plan['conda'],plan['tools'][tool]['prefix'],plan['tools']['samtools']['prefix'],
                                 tool,plan['calling_options'],call_inputs,plan['sample_id'])
        target=root/'calling-plan.json'; cycle.write(target,caller)
        print(f'Коллинг вариантов ({tool}): {bam.name} · референс {Path(call_inputs["reference"]).name}', flush=True)
        rc=calling.execute(path,target)
        c,h=bridge.context(path)
        c.update(genome_call=caller['directory'])
        bridge.save(path,c)
        if rc: return rc
        groups=fastqc_groups(root,plan['jobs'])
        fastqc_scopes={p:scope for scope,files in groups.items() for p in files}
        groups.update(native_report_groups(root,plan))
        groups['mapping']=[qualimap/'genome_results.txt',metrics]
        if table: groups['mapping'].append(table)
        print('MultiQC и FastQC Analyzer: отчёты текущего запуска',flush=True)
        call_dir=Path(caller['directory'])
        mapme=mapme_reports(root,plan)
        multi=qc.multiqc(multiqc_input_groups(groups,plan),calling_report=call_dir/'report.json',mapme_reports=mapme)
        inputs=[('qualimap',qualimap/'genome_results.txt'),('markduplicates',metrics)]
        if table: inputs.append(('bqsr',table))
        inputs.append(('multiqc',multiqc_table(multi)))
        assessment=qc.analyze([*(('fastqc',p) for p in fastqc_scopes),*inputs],fastqc_scopes)
        target=publish(path,root,bam,call_dir,multi,qualimap,metrics,table,assessment,mapme=mapme)
        print('Результаты:',target,flush=True)
        print('Интерактивный отчёт MultiQC:',target.parent/'multiqc_report.html',flush=True)
        return 0
    except (calling.Cancelled,KeyboardInterrupt):
        cycle.abort(path,'Полный цикл остановлен пользователем',cancelled=True); return 130
    except Exception as exc:
        cycle.abort(path,str(exc)); raise


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=('wizard','effective-mapper','effective-bqsr','freeze','preview','lane','select','finish','length'))
    for key in ('config','output','context','tools','conda','project','invocation'):
        p.add_argument('--'+key,type=Path)
    p.add_argument('--index',type=int)
    p.add_argument('--window',action='store_true',help='Использовать окно NGSMe')
    a=p.parse_args()
    try:
        if a.action=='wizard':
            window = WizardWindow.open(a.window, 'ПОЛНЫЙ ЦИКЛ — НАСТРОЙКА')
            with window.input_mode() if window else nullcontext():
                wizard(a.project,a.invocation,a.output,window)
        elif a.action=='effective-bqsr':
            print(genome_plan.bqsr_mode(read_json(a.config), a.project))
        elif a.action=='effective-mapper':
            config = read_json(a.config)
            require(isinstance(config, dict), 'Конфигурация должна быть объектом JSON')
            mapper = config['mapper']
            require(mapper in genome_plan.PROFILES, 'Неизвестный картировщик')
            if mapper == 'hisat-3n':
                options = config.get('mapping_options', {})
                require(isinstance(options, dict), 'mapping_options должен быть объектом')
                mapper = genome_plan.hisat_conversion(options)[0]
            print(mapper)
        elif a.action=='freeze': freeze(a)
        elif a.action=='preview': preview(read_json(a.config))
        elif a.action=='length': print(len(read_json(a.config)['jobs']))
        elif a.action=='lane': lane(a.context,a.index)
        elif a.action=='select': select(a.context)
        elif a.action=='finish': return finish(a.context)
        return 0
    except (KeyboardInterrupt,calling.Cancelled): return 130
    except (ValueError,RuntimeError,OSError,KeyError,TypeError,subprocess.SubprocessError,AnalyzerError) as exc:
        print('Полный цикл: '+str(exc),file=sys.stderr); return 3


if __name__=='__main__': sys.exit(main())
