"""Human-facing coursework report. All measurements and results come from the selected history."""
import re

from . import course_data
from .pdf_charts import grouped
from .pdf_layout import TOOLS, localized, stamp


ALLELES = {
    'snv':'Однонуклеотидные замены', 'insertion':'Вставки', 'deletion':'Делеции',
    'substitution':'Замены нескольких оснований', 'complex':'Сложные изменения',
    'multiallelic':'Несколько значений ALT', 'symbolic':'Символьные аллели',
    'uncertain':'Неоднозначные основания', 'reference':'Без конкретного ALT',
}


def number(value, digits=1):
    return f'{value:,.{digits}f}'.replace(',', ' ').replace('.', ',')


def elapsed(value):
    if value is None: return 'н/д'
    if value < 1: return number(value, 3)+' с'
    if value < 60: return number(value)+' с'
    minutes, seconds = divmod(round(value), 60)
    hours, minutes = divmod(minutes, 60)
    if hours: return f'{hours} ч {minutes:02d} мин'
    return f'{minutes} мин {seconds:02d} с'


def memory(value):
    if value is None: return 'н/д'
    mib = value / (1024 ** 2)
    if mib >= 1024: return number(mib/1024, 2)+' ГиБ'
    return number(mib)+' МиБ'


def file_size(value):
    if value is None: return 'н/д'
    if value < 1024: return grouped(value)+' Б'
    if value < 1024**2: return number(value/1024)+' КиБ'
    return memory(value)


def name(value):
    return str(value).replace('\\','/').rstrip('/').rsplit('/',1)[-1]


def read_labels(plan, roles):
    folder = str(plan.get('project') or '').replace('\\', '/').rstrip('/') + '/FastQ/'
    labels = []
    for role in ('SE', 'R1', 'R2'):
        if roles.get(role):
            path = str(roles[role]).replace('\\', '/')
            filename = path[len(folder):] if path.startswith(folder) else name(path)
            labels.append(f'{role} — {filename}')
    return labels


def paragraph_with_label(doc, label, value):
    return [doc.para(label,'table_head'), doc.para(value,'table_cell')]


def figure(doc, title, kind, data, caption):
    if not data: return
    doc.figure_number += 1
    doc.figure(f'Рисунок {doc.figure_number}. {title}',kind,data,caption)


def table(doc, title, headers, rows, fractions):
    if not rows: return
    doc.table_number += 1
    doc.add(f'Таблица {doc.table_number}. {title}', 'subheading')
    doc.table(headers,rows,fractions)


def raw_records(run):
    return {v['lane']:v['data'] for v in run['counts'] if v['phase']=='До обработки'}


def identity(doc, run):
    plan = run['plan'] or {}
    genome = bool(plan.get('mapper') and plan.get('caller'))
    sample = ', '.join(run['samples']) or plan.get('sample_id')
    subject = 'Картирование прочтений и поиск геномных вариантов' if genome else 'Анализ данных секвенирования'
    doc.add('Отчёт по курсовой работе','subheading')
    doc.add(subject,'title')
    description = ('Образец '+sample if sample else 'Проект '+doc.model['name'])
    description += '   •   '+stamp(run['start'])[:10]+'   •   '+localized(run['status'])
    doc.add(description,'note')
    doc.add('Цель работы','section')
    if genome:
        doc.add('Оценить качество прочтений, установить их положение на выбранном референсе и выявить участки, '
                'для которых данные образца поддерживают альтернативный аллель.')
    elif run['steps']:
        doc.add('Оценить результаты зарегистрированной обработки данных секвенирования и определить, '
                'какие выводы позволяют сделать полученные показатели.')
    else:
        doc.add('В выбранном запуске этапы обработки ещё не зарегистрированы.')


def materials(doc, run):
    doc.add('Материал исследования','section')
    plan = run['plan'] or {}
    if not plan:
        entries=run['inputs']
        if entries:
            rows=[[role,name(p),file_size(size)] for role,p,size in entries]
            table(doc,'Входные файлы',['Роль','Файл','Объём'],rows,[.21,.60,.19])
        else: doc.add('Сведения об исходных файлах в выбранной истории отсутствуют.')
        return
    profile=plan.get('profile',{})
    metadata=plan.get('qc',{}).get('metadata',{})
    jobs=plan.get('jobs',[])
    counts=raw_records(run)
    names={p for j in jobs for p in j['roles'].values()}
    modes={j['mode'] for j in jobs}
    unit='парные прочтения' if modes=={'pe'} else 'одиночные прочтения' if modes=={'se'} else 'прочтения SE и PE'
    details=[unit,'наборов — '+str(len(jobs)),'файлов FASTQ — '+str(len(names))]
    platforms=metadata.get('platform') or profile.get('platform')
    if platforms: details.append('платформа '+str(platforms))
    if metadata.get('study_type'): details.append('тип исследования по плану — '+str(metadata['study_type']))
    doc.add('Исходный материал — '+', '.join(details)+'.')
    inputs=plan.get('inputs',{})
    ref=inputs.get('reference') or profile.get('reference')
    if ref:
        refinfo=[name(ref)]
        for key in ('organism','assembly'):
            value=profile.get(key)
            if value and str(value).lower() not in ('unknown','unspecified'): refinfo.append(str(value))
        doc.add('Референс для картирования — '+', '.join(refinfo)+'.')
    for title,value in [('Интервалы исследования',inputs.get('targets')),('BAM образца сравнения',inputs.get('normal_bam'))]:
        if value: doc.add(title+' — '+name(value)+'.')
    if inputs.get('targets'):
        regions=run.get('call_regions') or {}
        if regions.get('single'):
            contig,left,right=regions['single']
            doc.add(f'Поиск вариантов ограничен участком {contig}, позиции {grouped(left+1)}–{grouped(right)} включительно. Длина участка — {grouped(right-left)} п. н.')
        elif regions.get('count'):
            doc.add(f"Поиск вариантов ограничен интервалами BED. Число интервалов — {grouped(regions['count'])}.")
        else: doc.add('Коллинг выполнен в пределах заданного файла BED.' if run['calling'] else 'План ограничивает коллинг интервалами BED.')
    rawfiles=[f for c in counts.values() for f in c.get('files',{}).values()]
    complete=bool(jobs) and all(j['id'] in counts for j in jobs)
    if complete:
        field='pairs' if modes=={'pe'} else 'total_reads'
        values=[counts[j['id']].get(field) for j in jobs]
        lengths=[int(n) for f in rawfiles for n,k in (f.get('lengths') or {}).items() if str(n).isdigit() and k]
        if all(type(n) is int for n in values):
            phrase='Объём исходной выборки — '+grouped(sum(values))+(' пар прочтений' if field=='pairs' else ' прочтений')
            if lengths:
                length=str(min(lengths)) if min(lengths)==max(lengths) else f'{min(lengths)}–{max(lengths)}'
                phrase+=f'. Длина исходных прочтений — {length} нт'
            doc.add(phrase+'.')
    if jobs:
        rows=[]
        for j in jobs:
            rows.append(['\n'.join(read_labels(plan,j['roles'])),j.get('library_id') or 'н/д'])
        if doc.mode=='full' or len(rows)<=4:
            table(doc,'Состав выборки',['Файлы прочтений','Библиотека'],rows,[.80,.20])
        else:
            doc.add('Первый набор — '+', '.join(read_labels(plan,jobs[0]['roles']))+'. Перечень всех наборов приведён в полном отчёте.','note')
    programs=[TOOLS.get(plan[k],plan[k]) for k in ('trimmer','mapper','caller') if k in plan]
    if programs: doc.add('Предусмотренный планом маршрут — '+' → '.join(programs)+'.')
    opts=profile.get('options',{})
    if plan.get('mapper')=='hisat-3n' and opts.get('base_change'):
        doc.add('Для HISAT-3N в настройках картирования задана пара оснований '+str(opts['base_change'])+'.','note')
    elif plan.get('requested_mapper')=='hisat-3n' and plan.get('mapper')=='hisat2':
        if plan.get('conversion_status')=='none':
            doc.add('По данным о подготовке библиотеки конверсия отсутствует. Для обычного четырёхбуквенного выравнивания выбран HISAT2.','note')
        elif plan.get('conversion_status')=='unknown':
            doc.add('Сведений о конверсии библиотеки нет. В плане выбран обычный режим HISAT2. Если библиотека подвергалась конверсии, этот режим может снизить долю картированных прочтений.','note')
    if plan.get('known_sites'):
        doc.add('План перекалибровки оценок качества предусматривает набор известных вариантов из '+', '.join(name(p) for p in plan['known_sites'])+'.','note')
    kept=course_data.retention(run)
    if kept:
        unit,data=kept
        before,after=(v for _,v in data)
        caption=f'После подготовки сохранилось {number(100*after/before,2)} % исходного числа.' if before else 'В исходной выборке зарегистрировано ноль прочтений.'
        if before and 0<after<before:
            caption+=' Уменьшение составило '+grouped(before-after)+(' пар.' if unit.startswith('Парные') else ' прочтений.')
        figure(doc,'Изменение объёма выборки','retention',data,unit+'. '+caption)


def metric_cells(s):
    time=elapsed(s['duration_s'])
    if s['duration_basis']=='partial' and s['duration_s'] is not None: time+=' †'
    rss=memory(s['peak_rss_bytes'])
    if s['peak_rss_bytes'] is None and s['command_peak_bytes'] is not None:
        rss=memory(s['command_peak_bytes'])+' *'
    if s['status']=='skipped' and s['duration_s'] is None: time='—'
    if s['status']=='skipped' and rss=='н/д': rss='—'
    return time,rss


def methods(doc, run, stages):
    doc.add('Методика и результаты этапов','section')
    if not stages:
        doc.add('Зарегистрированных этапов нет.')
        return
    rows=[]
    for i,s in enumerate(stages,1):
        title=str(i)+'. '+s['title']
        flags=[]
        if s.get('sample') and len(run['samples'])>1: flags.append(s['sample'])
        if s.get('branch') and len(run['bundles'])>1: flags.append(s['branch'])
        if s['status'] not in ('succeeded','recorded'): flags.append(localized(s['status']))
        method=s['aim']
        tools=[t for t in s['tools'] if t.casefold() not in (title+' '+method).casefold()]
        if tools: method+=' '+', '.join(tools)+'.'
        if flags: method=' · '.join(flags)+'. '+method
        rows.append([paragraph_with_label(doc,title,method),s['result'],*metric_cells(s)])
    table(doc,'Обработка и наблюдения',['Этап и назначение','Полученный результат','Время','Пик RAM'],
          rows,[.37,.39,.12,.12])
    note='Время этапа включает ожидание ресурсов и ввода-вывода. Пересечение параллельных задач учтено один раз. Пик RAM — наибольшая наблюдавшаяся сумма RSS одновременно работающих процессов этапа.'
    if any(s['duration_basis']=='history' for s in stages): note+=' Для этапов без мониторинга время восстановлено по отметкам истории.'
    if any(s['duration_basis']=='partial' for s in stages): note+=' † Учтены только операции с известным временем.'
    if any(s['peak_rss_bytes'] is None and s['command_peak_bytes'] is not None for s in stages):
        note+=' * Измерен максимум памяти одной завершённой команды.'
    if any(x=='н/д' for s in stages for x in metric_cells(s)): note+=' «н/д» означает отсутствие измерения.'
    if any(s['status']=='skipped' for s in stages): note+=' Прочерк обозначает пропущенную операцию.'
    doc.add(note,'note')


def coverage(doc,run):
    for section in run['alignment_quality']:
        if section['tool']!='qualimap': continue
        rows=[]
        for m in section['metrics']:
            match=re.fullmatch(r'Референс с глубиной ≥ (\d+)×',m['label'])
            if match and isinstance(m['value'],(int,float)):
                rows.append((int(match[1]),m['value']))
        if rows:
            rows.sort()
            table(doc,'Полнота покрытия референса по Qualimap',
                  ['Минимальная глубина, ×','Доля позиций с такой глубиной, %'],
                  [[grouped(n),number(v,2)] for n,v in rows],[.47,.53])


def fastqc_plot(doc,run):
    candidates=[]
    for record in run['qc']:
        if record['phase']!='До обработки': continue
        data=record['result'].get('extensions',{}).get('ngsme.legacy',{}).get('reads',{})
        series=[]
        for role,read in data.items():
            bins=[(b['start'],b['end'],b.get('median')) for b in read['metrics'].get('quality') or []]
            if any(q is not None for _,_,q in bins): series.append((role,bins))
        tails=[max(bins,key=lambda b:b[1])[2] for _,bins in series]
        available=[q for q in tails if q is not None]
        if available:
            candidates.append((min(available),record,series))
    if not candidates: return
    _,record,series=min(candidates,key=lambda entry:entry[0])
    plan = run.get('plan') or {}
    roles = next((job['roles'] for job in plan.get('jobs',[]) if job['id']==record['lane']), {})
    if not roles:
        legacy = record['result'].get('extensions',{}).get('ngsme.legacy',{})
        roles = {r['side']:r['source_filename'] for r in legacy.get('input_reports',[]) if r.get('source_filename')}
    caption='По вертикали показана медиана оценки Phred по позициям или интервалам позиций FastQC.'
    labels = read_labels(plan,roles)
    if labels:
        caption += ' Показаны профили '+', '.join(labels)+'.'
    if len(candidates)>1:
        caption+=' Для рисунка выбран набор с наименьшей медианой в последнем интервале хотя бы одного прочтения среди доступных исходных профилей.'
    if len(series)==2 and series[0][1]==series[1][1]:
        caption+=' Для двух прочтений медианы по всем показанным позициям совпали.'
    figure(doc,'Позиционное качество исходных прочтений','quality',series,caption)


def findings(doc,run,stages):
    doc.add('Анализ результатов','section')
    for c in run['calling']:
        for filename,values in c['results'].items():
            classes=values.get('variant_classes') or {}
            counted=[(label,classes[key]) for key,label in ALLELES.items() if classes.get(key,0)>0]
            if counted:
                figure(doc,'Состав записей '+name(filename),'retention',counted,
                       'Число записей VCF по классам относительно референса. Каждая строка с несколькими альтернативными аллелями учтена один раз в отдельном классе.')
    if doc.mode=='full':
        coverage(doc,run)
        fastqc_plot(doc,run)
    monitor=run.get('monitoring')
    measured=[(s['title'],s['duration_s']) for s in stages
              if s['duration_basis'] in ('monitor','history') and s['duration_s'] is not None and s['duration_s']>=1]
    if len(measured)>=2:
        longest=sorted(measured,key=lambda row:-row[1])[:3]
        figure(doc,'Самые длительные этапы обработки','retention',[(t,round(v)) for t,v in longest],
               'Длительность в секундах, округлённая до целых. В неё входит ожидание ресурсов. Пересекающиеся интервалы внутри этапа учтены один раз.')
    if monitor:
        doc.add('Вычислительные затраты','subheading')
        mem=monitor.get('memory',{})
        doc.add('Время наблюдения за циклом — '+elapsed(monitor.get('elapsed_s'))+
                '. Пиковая сумма RSS — '+memory(mem.get('peak_rss_bytes'))+
                ', сумма PSS с распределением общей памяти — '+memory(mem.get('peak_pss_bytes'))+'.')
        if doc.mode=='full' and monitor.get('peak_allocated_bytes') is not None:
            doc.add('Наибольший наблюдавшийся объём файлов на диске — '+memory(monitor['peak_allocated_bytes'])+
                    '. Периодические замеры могут пропускать короткие пики.','note')
    elif stages:
        doc.add('Замеры общего потребления RAM в истории этого запуска отсутствуют.','note')


def interpretation(doc,run):
    if run.get('selected'):
        rows=[]
        for a in run['selected']:
            loc=a['location']
            filename=name(loc.get('path') or loc.get('uri') or a['kind'])
            rows.append([filename,file_size(a['size_bytes'])])
        table(doc,'Итоговые файлы',['Результат','Размер'],rows,[.73,.27])
    if run.get('warnings'):
        doc.add('Доступность подтверждающих данных','subheading')
        doc.add('При чтении исходной истории зарегистрированы ограничения: '+str(len(run['warnings']))+'. Показатели рассчитаны по доступным подтверждённым материалам.')
        for warning in run['warnings'][:3]:
            doc.add(warning,'note')
    doc.add('Источники результатов','subheading')
    doc.add('История проекта '+doc.model['name']+', запуск '+run['id']+'. Снимок истории № '+str(doc.model['snapshot']['last_seq'])+'.','note')
    if doc.mode=='full':
        tools=(run['plan'] or {}).get('tools',{})
        versions=[]
        for key,spec in tools.items():
            declared=str(spec.get('version') or '').splitlines()
            if not declared: continue
            v=re.search(r'(?<![\w.])v?(\d+(?:\.\d+)+(?:[-+][\w.]+)?)',declared[0],flags=re.I)
            if v: versions.append(TOOLS.get(key,key)+' '+v[1])
        if versions: doc.add('Версии программ по плану запуска — '+', '.join(versions)+'.','note')
        references=[]
        for key,source in (('sickle-trim','Sickle — github.com/najoshi/sickle'),
                           ('seqmap','SeqMap — jhui2014.github.io/seqmap'),
                           ('strelka','Strelka2 — github.com/Illumina/strelka'),
                           ('fastp','fastp — github.com/OpenGene/fastp'),
                           ('bwa','BWA — github.com/lh3/bwa'),
                           ('bcftools','BCFtools — samtools.github.io/bcftools')):
            if key in tools: references.append(source)
        if 'hisat-3n' in tools: references.append('HISAT-3N — daehwankimlab.github.io/hisat2/hisat-3n/')
        if 'freebayes' in tools: references.append('FreeBayes — github.com/freebayes/freebayes')
        if 'cutadapt' in tools: references.append('Cutadapt — cutadapt.readthedocs.io')
        if run['mapping'] or run['calling']: references.append('Спецификации SAM/BAM и VCF — samtools.github.io/hts-specs')
        if references: doc.add('Описание методов и форматов. '+' • '.join(references)+'.','note')
    doc.room(160)
    doc.add('Выводы','section')
    for i,line in enumerate(course_data.conclusions(run),1):
        doc.add(f'{i}. {line}')


def coursework(doc,run):
    identity(doc,run)
    materials(doc,run)
    stages=course_data.stages(run)
    if run['plan'] and stages: doc.room(345)
    methods(doc,run,stages)
    if stages or run['calling'] or run['mapping']: findings(doc,run,stages)
    interpretation(doc,run)

