"""Scientific stages and interpretation of a single, frozen NGSMe history run."""
from collections import Counter
from datetime import datetime
from decimal import Decimal
from pathlib import PurePosixPath

from .monitor_summary import times


# Each recorded operation belongs to one stage. QC, decisions and mapping workers
# can repeat for several lanes, but their input sample and analysis branch still matter.
METHODS = {
    'acquire': ('Получение исходных прочтений', 'Загрузка данных по идентификатору SRA и подготовка FASTQ для дальнейшего анализа.'),
    'raw_qc': ('Контроль исходных прочтений', 'Оценка качества оснований и адаптерного сигнала позволяет выбрать обработку для каждого набора.'),
    'trim': ('Подготовка прочтений', 'Триммирование по выбранным для набора правилам ограничивает влияние технических последовательностей и низкокачественных оснований.'),
    'post_qc': ('Контроль после подготовки', 'Сопоставление результатов FastQC и числа прочтений до и после обработки показывает эффект триммирования.'),
    'map': ('Картирование на референс', 'Поиск референсных координат прочтений позволяет сопоставить основания образца с выбранной сборкой.'),
    'duplicates': ('Пометка дубликатов', 'Picard MarkDuplicates помечает вероятные дубликаты, чтобы их можно было учесть при анализе выравниваний.'),
    'bqsr': ('Перекалибровка качества оснований', 'GATK строит модель ошибок по группам прочтений с учётом известных вариантов и применяет поправки к оценкам качества.'),
    'bam_qc': ('Оценка качества выравниваний', 'Qualimap оценивает качество картирования, среднюю глубину и распределение покрытия референса.'),
    'call': ('Поиск генетических вариантов', 'Коллер сопоставляет основания в выравниваниях с референсом и оценивает генотипы согласно выбранной модели.'),
    'combined_qc': ('Сводный контроль качества', 'Объединение отчётов позволяет сопоставить показатели прочтений и выравниваний в одном анализе.'),
    'publish': ('Сохранение результатов', 'Публикация выбранных файлов фиксирует результат, доступный для последующего анализа.'),
    'setup_qc': ('Подготовка контроля качества', 'Проверка исходных файлов и настроек определяет возможность запуска оценки качества.'),
    'stop': ('Остановка обработки', 'Журнал фиксирует состояние работы и причину остановки.'),
    'pdf': ('Подготовка отчёта', 'Отчёт составляется по зафиксированному состоянию истории проекта.'),
}
OPERATIONS = {
    'sra.download':'acquire', 'sra.convert':'acquire', 'reads.publish':'publish',
    'processing.decision':'raw_qc', 'reads.trim':'trim', 'qc.compare':'post_qc',
    'reads.mapping':'map', 'reads.mapping_and_incremental_merge':'map',
    'qc.markduplicates':'duplicates', 'qc.bqsr.train':'bqsr', 'qc.bqsr.apply':'bqsr',
    'qc.qualimap':'bam_qc', 'variants.call':'call', 'qc.multiqc':'combined_qc',
    'qc.interpret_alignment':'combined_qc', 'quality.publish':'publish', 'results.publish':'publish',
    'qc.prepare':'setup_qc', 'route.stop':'stop', 'reports.pdf.brief':'pdf', 'reports.pdf.full':'pdf',
}
NAMES = {'fastqc':'FastQC','cutadapt':'Cutadapt','trimmomatic':'Trimmomatic','fastp':'fastp',
         'trim_galore':'Trim Galore','bbduk.sh':'BBDuk','sickle':'Sickle','hisat-3n':'HISAT-3N',
         'hisat2':'HISAT2','freebayes':'FreeBayes','strelka':'Strelka2','gatk4':'GATK',
         'qualimap':'Qualimap','multiqc':'MultiQC','picard':'Picard MarkDuplicates',
         'samtools':'SAMtools','fastqc-analyzer':'FastQC Analyzer'}
NAMES.update({'seqmap':'SeqMap','sickle-trim':'Sickle','strelka2':'Strelka2','mapme':'MapMe'})
TRIMMING = {'ADAPTER_TRIMMING':'удаление адаптеров', 'QUALITY_TRIMMING':'обрезка по качеству',
            'LENGTH_FILTERING':'отбор по длине', 'N_FILTERING':'фильтрация по неопределённым основаниям'}


def number(value, digits=2):
    if isinstance(value,int):
        return format(value,',').replace(',',' ')
    if value and not round(value,digits): return format(Decimal(f'{value:.2g}'),'f').replace('.',',')
    return f'{value:.{digits}f}'.rstrip('0').rstrip('.').replace('.',',')


def retention(run):
    """Inputs selected for mapping. A skipped trimming step retains its raw lane."""
    jobs=(run.get('plan') or {}).get('jobs',[])
    if not jobs: return None
    paired=all(j['mode']=='pe' for j in jobs)
    field='pairs' if paired else 'total_reads'
    before=after=0
    for job in jobs:
        counts=[c for c in run.get('counts',[]) if c['lane']==job['id']]
        resolutions=[v for v in run.get('resolutions',[]) if v['lane']==job['id']]
        raw=[c for c in counts if c['phase']=='До обработки']
        if len(raw)!=1 or len(resolutions)!=1:
            return None
        value=raw[0]['data'].get(field)
        post=[c for c in counts if c['phase']=='После обработки' and c['branch']==raw[0]['branch']]
        pick=resolutions[0]['data']['status']
        selected=value if pick=='skip' else post[0]['data'].get(field) if pick=='run' and len(post)==1 else None
        if type(value) is not int or type(selected) is not int: return None
        before+=value
        after+=selected
    title='Парные прочтения, число пар' if paired else 'Число прочтений'
    return title,[('Исходные',before),('После подготовки',after)]


def _phase_key(step,measurement):
    key=step['key']
    if key.removesuffix('.after') in ('reads.validate_count','qc.fastqc','qc.interpret'):
        after=key.endswith('.after') or measurement.get('phase')=='post' or step.get('phase')=='После обработки'
        return 'post_qc' if after else 'raw_qc'
    return OPERATIONS.get(key,key)


def _elapsed(rows):
    # Do not union absolute journal timestamps with monotonic kernel timestamps.
    active=[(s,m) for s,m in rows if s['status'] not in ('skipped','blocked')]
    peak=max((m['peak_rss_bytes'] for _,m in active if m.get('peak_rss_bytes') is not None),default=None)
    direct=max((m['max_command_wait4_bytes'] for _,m in active if m.get('max_command_wait4_bytes') is not None),default=None)
    monitored=[(m.get('start_ns',m.get('t')),m.get('end_ns')) for _,m in active]
    precise=[(a,b) for a,b in monitored if a is not None and b is not None]
    if precise and len(precise)==len(active):
        return times(precise)['active_s'],'monitor',peak,direct
    historical=[]
    for s,_ in active:
        if s.get('start') and s.get('end'):
            historical.append(tuple(round(datetime.fromisoformat(s[k].replace('Z','+00:00')).timestamp()*1e9)
                                    for k in ('start','end')))
    if historical and (len(historical)==len(active) or len(historical)>len(precise)):
        return times(historical)['active_s'],'history' if len(historical)==len(active) else 'partial',peak,direct
    return times(precise)['active_s'],'partial' if precise else None,peak,direct


def _status(steps):
    values={s['status'] for s in steps}
    if values <= {'succeeded','skipped','recorded'}:
        return 'skipped' if values=={'skipped'} else 'succeeded'
    for status in ('failed','cancelled','blocked','running'):
        if status in values:
            return status
    return 'partial'


def _tools(key,run,steps):
    plan=run.get('plan') or {}
    recorded=[(s.get('execution') or {}).get('tool_name') for s in steps if s['status']=='succeeded']
    names={str(t).lower() for t in recorded if t}
    keys={s['key'].removesuffix('.after') for s in steps}
    if key in ('raw_qc','post_qc'):
        selected=[v for k,v in [('qc.fastqc','fastqc'),('qc.interpret','fastqc-analyzer')] if k in keys]
    elif key=='map': selected=[plan.get('mapper')] + (['samtools'] if 'reads.mapping_and_incremental_merge' in keys else [])
    elif key=='trim': selected=[plan.get('trimmer')]
    elif key=='call': selected=[plan.get('caller')]
    elif key=='combined_qc':
        selected=[v for k,v in [('qc.multiqc','multiqc'),('qc.interpret_alignment','fastqc-analyzer')] if k in keys]
    else: selected=[{'bqsr':'gatk4','duplicates':'picard','bam_qc':'qualimap'}.get(key)]
    if not any(selected): selected=sorted(n for n in names if n not in ('ngsme','python','ngsme-cycle'))
    return list(dict.fromkeys(NAMES.get(t,t) for t in selected if t))


def _qc_metrics(run,tool,label):
    return [m for section in run.get('alignment_quality',[]) if section.get('tool')==tool
            for m in section.get('metrics',[]) if m.get('label')==label and type(m.get('value')) in (float,int)]


def _gvcf(filename):
    name=PurePosixPath(filename).name.lower()
    return name.startswith('genome.') or '.g.vcf' in name or '.gvcf' in name


def _variant_text(run):
    parts=[]
    for call in run.get('calling',[]):
        for filename,item in call.get('results',{}).items():
            count=item.get('records')
            if type(count) is int:
                name=PurePosixPath(filename).name
                sentence=f'Число записей в {name} — {number(count)}.'
                if _gvcf(name):
                    sentence+=' gVCF включает блоки референсных позиций.'
                parts.append(sentence)
    return ' '.join(parts)


def _mapping_text(run):
    if not run.get('mapping'): return ''
    mapping=run['mapping'][-1]
    total=mapping.get('records')
    if type(total) is not int: return ''
    if mapping.get('mapped_only'):
        reads=mapping.get('input_reads')
        mapped=mapping.get('primary_mapped')
        if type(reads) is not int or type(mapped) is not int or not 0<=mapped<=min(reads,total):
            return f'В BAM сохранено картированных записей — {number(total)}. Для расчёта доли картированных прочтений недостаточно данных.'
        text=f'Из {number(reads)} прочтений картировано {number(mapped)}'
        if reads: text+=f' ({number(100*mapped/reads)} %)'
        text+=f'. Без первичного выравнивания — {number(reads-mapped)}. В BAM сохранено картированных записей — {number(total)}.'
        if total>mapped: text+=' Одно прочтение может иметь дополнительные выравнивания.'
        return text
    text=f'В общем BAM {number(total)} записей'
    if type(mapping.get('mapped')) is int and total>0:
        mapped=mapping['mapped']
        text+=f', из них картировано {number(mapped)} ({number(100*mapped/total)} %)'
    kept=retention(run)
    if kept:
        selected=kept[1][1][1] * (2 if kept[0].startswith('Парные') else 1)
        if total>selected:
            return text+'. Одно прочтение может иметь несколько записей выравнивания. Доля относится к записям BAM.'
    return text+'.'


def _qc_text(run,group):
    ids=set(group['step_ids'])
    reports=[q['result'] for q in run.get('qc',[]) if q['step_id'] in ids]
    decisions=Counter(q.get('preprocessing_plan',{}).get('decision') for q in reports)
    observations=[]
    for code,label in [('RECOMMENDED','рекомендована обработка'),('NOT_INDICATED','существенных показаний нет'),
                       ('CONSIDER','предложено рассмотреть обработку'),('INSUFFICIENT_DATA','недостаточно данных')]:
        if decisions[code]: observations.append(f'{label} — {decisions[code]}')
    sentences=[]
    if observations:
        sentences.append('По результатам контроля качества '+', '.join(observations)+'.')
    findings=[f for q in reports for f in q.get('extensions',{}).get('ngsme.legacy',{}).get('findings',[])]
    adapter=[f['values']['max_single_adapter_percent'] for f in findings if f['code']=='ADAPTER_SIGNAL'
             and isinstance(f['values'].get('max_single_adapter_percent'),(int,float))]
    tail=[f['values']['minimum_median_q'] for f in findings if f['code']=='LOW_QUALITY_TAIL'
          and isinstance(f['values'].get('minimum_median_q'),(int,float))]
    if adapter: sentences.append(f'Наибольший сигнал одного адаптера достигал {number(max(adapter))} % прочтений.')
    if tail: sentences.append(f'На 3′-конце медиана качества снижалась до Q{number(min(tail))}.')
    return sentences


def _results(run,group,steps):
    key=group['key']
    result=[]
    if key in ('raw_qc','post_qc'): result.extend(_qc_text(run,group))
    # Run-wide evidence has no branch identifier. Only use it for a sample/branch
    # that can be identified unambiguously by the plan and history.
    cohort=group['sample']
    plan=run.get('plan') or {}
    same_sample=cohort==plan.get('sample_id') if plan.get('sample_id') else len(run.get('samples',[]))<=1
    single=group['main_scope'] and same_sample
    if single and key in ('raw_qc','post_qc') and any(s['key']=='reads.validate_count' and
                                                      s['status']=='succeeded' for s in steps):
        phase='До обработки' if key=='raw_qc' else 'После обработки'
        counted=[c['data'] for c in run.get('counts',[]) if c['phase']==phase and c['branch']==group['branch']
                 and (not group['lanes'] or c['lane'] in group['lanes'])]
        if counted and len({c.get('dataset_id') for c in counted})==len(counted):
            if all(c.get('pairs_verified') and type(c.get('pairs')) is int for c in counted):
                result.insert(0,'По идентификаторам R1/R2 проверено пар — '+number(sum(c['pairs'] for c in counted))+'.')
                if key=='post_qc':
                    orphan_files=[v for c in counted for role,v in c.get('files',{}).items()
                                  if role in ('singletons','unpaired_R1','unpaired_R2')]
                    singles=sum(v['reads'] for v in orphan_files) if all(type(v.get('reads')) is int for v in orphan_files) else 0
                    if singles>0:
                        result.append('Отдельно сохранено одиночных прочтений — '+number(singles)+
                                      '. Для парного картирования используются согласованные R1 и R2.')
            elif all(type(c.get('total_reads')) is int for c in counted):
                result.insert(0,'По записям FASTQ подсчитано прочтений — '+number(sum(c['total_reads'] for c in counted))+'.')
    if key=='trim':
        lanes=set(group['lanes'])
        res=[v['data'] for v in run.get('resolutions',[]) if v['branch']==group['branch'] and
             ((v['lane'] in lanes) if lanes else single)]
        operations=list(dict.fromkeys(TRIMMING[op] for v in res if v.get('status')=='run'
                                      for op in v.get('operations',[]) if op in TRIMMING))
        count=Counter(s['status'] for s in steps)
        result.append(f"Выполнено обработок — {count['succeeded']}, пропущено — {count['skipped']}.")
        if operations and count['succeeded']:
            result.append('Применены '+', '.join(operations)+'.')
            if any(v.get('parameter_origin')=='user' for v in res if v.get('status')=='run'):
                result.append('Параметры этой обработки задал пользователь.')
            cutoffs=sorted({v['quality'] for v in res if v.get('status')=='run' and 'QUALITY_TRIMMING' in v.get('operations',[])
                            and type(v.get('quality')) is int})
            lengths=sorted({v['minimum_length'] for v in res if v.get('status')=='run' and 'LENGTH_FILTERING' in v.get('operations',[])
                            and type(v.get('minimum_length')) is int})
            if cutoffs: result.append('Порог качества — '+', '.join('Q'+str(v) for v in cutoffs)+'.')
            if lengths: result.append('Порог длины — '+', '.join(map(str,lengths))+' нт.')
    if single:
        if key=='map':
            result.append(_mapping_text(run))
            if plan.get('mapper') in ('seqmap','mapme') and run.get('mapping'):
                bam=run['mapping'][-1]
                threshold_count=bam.get('mapped_ge20')
                if type(threshold_count) is int:
                    result.append(f'Картированных записей с MAPQ ≥ 20 — {number(threshold_count)}.')
                if type(bam.get('mapped_ge30')) is int:
                    result.append(f'Картированных записей с MAPQ ≥ 30 — {number(bam["mapped_ge30"])}.')
            native=(run.get('monitoring') or {}).get('stages',{})
            if native.get('mapping.align'):
                jobs=native['mapping.align']
                timing=(', время работы — '+number(jobs['active_s'])+' с' if jobs.get('active_s') is not None else '')
                result.append(f"Заданий картирования — {jobs['tasks']}"+timing+'.')
            if native.get('mapping.merge'):
                merges=native['mapping.merge']
                timing=(' за '+number(merges['active_s'])+' с' if merges.get('active_s') is not None else '')
                result.append(f"Объединений BAM с проверкой — {merges['tasks']}"+timing+'.')
            if native.get('mapping.align'):
                result.append('Время всего этапа включает ожидание вычислительных ресурсов, подготовку и проверки.')
        elif key=='duplicates':
            duplicate=_qc_metrics(run,'markduplicates','Дубликаты пар')
            inspected=_qc_metrics(run,'markduplicates','Проверено пар')
            if duplicate: result.append('Пар, помеченных как дубликаты, — '+number(sum(x['value'] for x in duplicate))+
                (' из '+number(sum(x['value'] for x in inspected))+' проверенных.' if inspected else '.'))
        elif key=='bqsr':
            observations=_qc_metrics(run,'bqsr','Наблюдения замен')
            if observations:
                result.append(f"Для модели ошибок замены учтено {number(sum(m['value'] for m in observations))} "
                              f"наблюдений оснований. Групп прочтений — {len({m['group'] for m in observations})}.")
            if 'ApplyBQSR' in (run.get('publication') or {}).get('bam_processing',[]):
                result.append('Коллеру передан BAM с перекалиброванными оценками качества.')
        elif key=='bam_qc':
            for label in ('Среднее покрытие референса','Референс с глубиной ≥ 10×'):
                values=_qc_metrics(run,'qualimap',label)
                if len(values)==1:
                    value=values[0]['value']
                    suffix=' (с точностью сводки Qualimap)' if value==0 else ''
                    result.append(label+' — '+number(value)+' '+values[0]['unit']+suffix+'.')
            if plan.get('inputs',{}).get('targets') and result:
                result.append('Здесь показатели относятся ко всему референсу. Для области BED глубину оценивают отдельно.')
        elif key=='call': result.append(_variant_text(run))
        elif key=='combined_qc':
            sections=run.get('alignment_quality',[])
            if sections:
                names=list(dict.fromkeys(v['name'] for v in sections))
                result.append('В сводку включены отчёты '+', '.join(names)+'.')
        elif key=='publish' and run.get('selected'):
            names=[PurePosixPath(a['location'].get('path') or a['kind']).name for a in run['selected']]
            result.append('Итоговые файлы — '+', '.join(names[:4])+(' и другие' if len(names)>4 else '')+'.')
    result=[v for v in result if v]
    if group['status']=='skipped':
        if key=='bqsr' and plan and not plan.get('known_sites'):
            return 'Этап пропущен. В плане отсутствуют известные варианты для построения модели ошибок.'
        return 'В истории зарегистрирован пропуск этапа.'
    if group['status'] in ('failed','cancelled','blocked','running','partial'):
        result.append({'failed':'На этапе зарегистрирована ошибка.', 'cancelled':'Выполнение прервано.',
                       'blocked':'Запуск этапа заблокирован.', 'running':'Завершение этапа ещё не зарегистрировано.',
                       'partial':'Этап выполнен частично.'}[group['status']])
        codes=list(dict.fromkeys((s.get('error') or {}).get('code') for s in steps if s.get('error')))
        if any(codes): result.append('Код ошибки — '+', '.join(c for c in codes if c)+'.')
    if not result:
        outputs={a['artifact_id']:a for s in steps for a in s.get('outputs',[]) if a.get('artifact_id')
                 and a.get('kind') not in ('execution.log','tool.log')}
        if outputs:
            result.append(f'Зарегистрировано выходных файлов — {number(len(outputs))}.')
        else: result.append('Завершение операции зарегистрировано в истории проекта.')
    return ' '.join(result)


def stages(run):
    """Collapse jobs, decisions and skipped operations into ordered scientific stages."""
    monitor=run.get('monitoring') or {}
    records=list(run.get('steps',[]))
    for choice in run.get('decisions',[]):
        records.append(dict(id=choice['id'],key='processing.decision',seq=choice['seq'],sample=choice.get('sample'),
                            branch=choice['branch'],branch_id=choice['branch_id'],status='recorded',start=choice['at']))
    cohorts={}
    for step in sorted(records,key=lambda s:s['seq']):
        sid=step['id']
        measured=monitor.get('steps',{}).get(sid) or monitor.get('decisions',{}).get(sid,{})
        key=_phase_key(step,measured)
        sample=step.get('sample')
        if not sample and len(run.get('samples',[]))==1: sample=run['samples'][0]
        cohorts.setdefault((sample,step['branch_id'],key),[]).append((step,measured))
    main={b['id'] for b in run.get('bundles',[]) if b.get('kind')=='main'}
    branches={branch for _,branch,_ in cohorts}
    result=[]
    for (sample,branch,key),rows in cohorts.items():
        steps=[s for s,_ in rows]
        duration,basis,rss,command_rss=_elapsed(rows)
        title,aim=METHODS.get(key,(key,'Операция зарегистрирована в истории проекта.'))
        plan=run.get('plan') or {}
        if key=='map' and plan.get('mapper')=='seqmap' and plan.get('profile',{}).get('mapq_model'):
            aim=('SeqMap независимо ищет координаты R1 и R2. Конвертер восстанавливает сведения о партнёрах, '
                 'формирует парный BAM и присваивает качество картирования по модели MAPQ для этого референса и режима поиска.')
        if key=='call' and plan.get('caller') in ('strelka','strelka2'):
            mode=plan.get('calling_options',{}).get('mode')
            if mode=='germline':
                aim='Strelka2 в герминальном режиме оценивает варианты и генотипы образца по выровненным прочтениям.'
            elif mode=='somatic':
                aim='Strelka2 сопоставляет BAM опухоли и нормы для поиска соматических замен и коротких вставок или делеций.'
            if 'targets' in plan.get('inputs',{}): aim+=' Анализ ограничен интервалами из файла BED.'
        group=dict(key=key,title=title,aim=aim,sample=sample,branch=steps[0]['branch'],main_scope=(branch in main if main else len(branches)==1),
                   status=_status(steps),step_ids=[s['id'] for s in steps],occurrences=len(steps),duration_s=duration,
                   duration_basis=basis,peak_rss_bytes=rss,command_peak_bytes=command_rss,tools=_tools(key,run,steps),
                   lanes=list(dict.fromkeys(m.get('lane') or s.get('lane') for s,m in rows if m.get('lane') or s.get('lane'))))
        group['result']=_results(run,group,steps)
        result.append(group)
    return result


def conclusions(run):
    """Quantified outcomes and their limits, using registered evidence only."""
    statements=[]
    counts=retention(run)
    if counts:
        before,after=(n for _,n in counts[1])
        if before:
            noun='пар' if counts[0].startswith('Парные') else 'прочтений'
            statements.append(f'После подготовки сохранено {number(after)} из {number(before)} {noun} '
                              f'({number(100*after/before)} %).')
    if run.get('mapping'): statements.append(_mapping_text(run))
    coverage=_qc_metrics(run,'qualimap','Референс с глубиной ≥ 1×')
    if len(coverage)==1:
        v=coverage[0]['value']
        if v==0:
            statements.append('В сводке Qualimap доля позиций референса с покрытием ≥ 1× указана как 0 %. '
                              'Для уточнения малой доли покрытых позиций нужен подсчёт по BAM.')
        elif 0<v<1:
            statements.append(f'По данным Qualimap хотя бы одним прочтением покрыто около {number(v,4)} % '
                              'позиций всего референса. Генотипы в непокрытых позициях остаются неизвестными.')
        elif 1<=v<100:
            statements.append(f'По сводке Qualimap около {number(100-v)} % позиций референса остались без покрытия. '
                              'По этим позициям определить генотип из прочтений нельзя.')
    variants=_variant_text(run)
    plan=run.get('plan') or {}
    if variants:
        statements.append(variants)
        if plan.get('inputs',{}).get('targets'):
            statements.append('Вывод о вариантах ограничен интервалами выбранного файла BED.')
        records_per_vcf=[item.get('records') for call in run.get('calling',[])
                         for name,item in call.get('results',{}).items() if not _gvcf(name)]
        if records_per_vcf and all(n==0 for n in records_per_vcf):
            statements.append('Для интерпретации пустого вариантного VCF нужно проверить покрытие и уверенность '
                              'определения генотипов в исследованных позициях.')
        else:
            statements.append('Точность вызванных вариантов оценивают сравнением с эталонными генотипами в областях уверенного определения.')
    opts=plan.get('profile',{}).get('options',{})
    if plan.get('mapper')=='mapme' and plan.get('mapq_warning'):
        statements.append(plan['mapq_warning'])
    if plan.get('mapper')=='seqmap' and run.get('mapping'):
        if opts.get('indels')==0:
            statements.append('При картировании допускались только замены. Прочтения с разрывами выравнивания '
                              'могли остаться без координат, что ограничивает чувствительность поиска вставок и делеций.')
        elif opts.get('indels')==1:
            statements.append('При картировании допускались однонуклеотидные вставки и делеции. '
                              'Чувствительность поиска более длинных событий ограничена.')
        if run['mapping'][-1].get('mapped_ge20')==0:
            statements.append('В объединённом BAM отсутствуют выравнивания с MAPQ ≥ 20. '
                              'При фильтрации по качеству картирования коллер может потерять поддержку вариантов.')
    if plan.get('mapper')=='hisat-3n' and opts.get('base_change') and variants:
        change=opts['base_change'].replace(',','→')
        statements.append(f'При картировании задана конверсия {change}. Для интерпретации соответствующих замен требуется учитывать способ подготовки библиотеки.')
    if run['status']!='succeeded':
        statements.append('Представлены данные, зарегистрированные к моменту остановки или формирования отчёта. '
                          'Завершение всего анализа не подтверждено.')
    if not statements:
        if run.get('selected'): statements.append(f"В истории выбраны итоговые файлы ({len(run['selected'])}).")
        else: statements.append('Итоговые файлы и количественные результаты в истории запуска отсутствуют.')
    return [s for s in statements if s]

