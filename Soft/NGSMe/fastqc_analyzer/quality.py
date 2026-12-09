"""Interpret native BAM QC and MultiQC tables without running external programs."""
import csv
import hashlib
import io
import math
import re
from pathlib import Path

from . import __build__
from .errors import ArgumentError, ReportError
from .metrics import normalise
from .parser import parse_report

LABELS = {'qualimap': 'Qualimap BAM QC', 'markduplicates': 'Picard MarkDuplicates',
          'bqsr': 'GATK BaseRecalibrator', 'multiqc': 'MultiQC', 'fastqc': 'FastQC'}
QUALIMAP = {
    'number of reads': ('Выравниваний в отчёте', 'записей'),
    'number of mapped reads': ('Картировано по Qualimap', 'записей'),
    'number of mapped reads with mapping quality >= 30': ('Картировано с MAPQ ≥ 30', 'записей'),
    'number of duplicated reads (flagged)': ('Помечено дубликатов', 'записей'),
    'mean coverage': ('Среднее покрытие референса', '×'),
    'mean mapping quality': ('Среднее качество картирования', 'Phred'),
    'mean insert size': ('Средний размер вставки', 'нт'),
}


def metric(label, value, unit='', group=''):
    return dict(label=label, value=value, unit=unit, group=group)


def numeric(value, integer=False):
    try:
        value = str(value).replace(',', '')
        n = int(value) if integer else float(value)
        if not math.isfinite(n) or n < 0:
            raise ValueError()
        return n
    except (ValueError, OverflowError) as exc:
        raise ReportError('Некорректное числовое значение: '+str(value)) from exc


def qualimap(text):
    rows = []
    notes = []
    for line in text.splitlines():
        breadth=re.search(r'There is a ([\d.]+)% of reference with a coverage(?:Data)? >= (1|10|20|30)X\b',line,re.I)
        if breadth:
            percentage=numeric(breadth[1])
            if percentage>100: raise ReportError('Доля покрытия вне диапазона')
            rows.append(metric('Референс с глубиной ≥ '+breadth[2]+'×',percentage,'%'))
        key, sep, val = line.partition('=')
        name = key.lower().strip()
        if name=='mean coveragedata': name='mean coverage'
        if sep and name in QUALIMAP:
            label, unit = QUALIMAP[name]
            m = re.match(r'\s*([\d.,]+(?:[Ee][+-]?\d+)?)(?=\s|[Xx%]|$)', val)
            if not m:
                raise ReportError('Отсутствует значение Qualimap: '+name)
            rows.append(metric(label, numeric(m[1], unit=='записей'), unit))
    values={v['label']:v['value'] for v in rows}
    total,mapped=values.get('Выравниваний в отчёте'),values.get('Картировано по Qualimap')
    if total and mapped is not None:
        if mapped>total: raise ReportError('Число картированных записей превышает общее число')
        notes.append(f'Картировано {100*mapped/total:.2f}% записей, учтённых Qualimap.')
    if 'Референс с глубиной ≥ 1×' in values:
        notes.append(f"Без покрытия осталось {100-values['Референс с глубиной ≥ 1×']:.2f}% референса.")
    return rows, notes+['Среднее покрытие и доля покрытых позиций описывают разные свойства данных.']


def markduplicates(text):
    rows = []
    notes = []
    fields = None
    for line in text.splitlines():
        if line.startswith('LIBRARY\t'):
            fields = line.split('\t')
            if 'PERCENT_DUPLICATION' not in fields:
                raise ReportError('Нет столбца PERCENT_DUPLICATION')
            continue
        if fields and not line.strip():
            break
        if fields:
            values = line.split('\t')
            if len(values) != len(fields):
                raise ReportError('Оборвана строка метрик Picard')
            d = dict(zip(fields, values))
            group = d['LIBRARY']
            if d['PERCENT_DUPLICATION'].strip().lower() in ('nan','?','na',''):
                notes.append(f'{group}: Picard не определил долю дубликатов.')
            else:
                fraction = numeric(d['PERCENT_DUPLICATION'])
                if fraction > 1:
                    raise ReportError('PERCENT_DUPLICATION вне диапазона 0–1')
                rows.append(metric('Дубликаты среди обследованных прочтений', round(fraction*100, 4), '%', group))
            for col, label, unit in [('READ_PAIRS_EXAMINED','Проверено пар','пар'),
                                     ('READ_PAIR_DUPLICATES','Дубликаты пар','пар'),
                                     ('UNPAIRED_READ_DUPLICATES','Дубликаты одиночных прочтений','прочтений'),
                                     ('READ_PAIR_OPTICAL_DUPLICATES','Оптические дубликаты пар','пар')]:
                if d.get(col):
                    rows.append(metric(label, numeric(d[col], True), unit, group))
    return rows, notes+['Доля Picard учитывает парные и одиночные прочтения по библиотекам. Пометка сохраняет записи в BAM.']


def bqsr(text):
    rows, in_table, fields = [], False, None
    notes=[]
    for line in text.splitlines():
        if line.startswith('#:GATKTable:RecalTable0:'):
            in_table, fields = True, None
        elif in_table:
            if not line.strip() or line.startswith('#'):
                break
            cols = line.split()
            if fields is None:
                fields = cols
                if not {'ReadGroup','EventType','EmpiricalQuality','EstimatedQReported','Observations','Errors'} <= set(cols):
                    raise ReportError('Некорректный заголовок RecalTable0')
                continue
            if len(cols) != len(fields):
                raise ReportError('Оборвана строка RecalTable0')
            d = dict(zip(fields, cols))
            if d['EventType'] != 'M':
                continue
            group = d['ReadGroup']
            for key, label, unit in [('Observations','Наблюдения замен','оснований'),
                                     ('Errors','Оценка числа ошибок','оснований'),
                                     ('EstimatedQReported','Сообщённое качество','Phred'),
                                     ('EmpiricalQuality','Эмпирическое качество','Phred')]:
                rows.append(metric(label, numeric(d[key],key=='Observations'), unit, group))
            if int(d['Observations'])>0:
                delta=float(d['EmpiricalQuality'])-float(d['EstimatedQReported'])
                notes.append(f'{group}: разность эмпирического и сообщённого качества до применения модели {delta:+.2f} Phred.')
    if in_table and fields and not rows:
        return [], ['В RecalTable0 отсутствуют наблюдения замен. Данных для оценки перекалибровки недостаточно.']
    if not rows:
        raise ReportError('В отчёте отсутствует таблица GATK RecalTable0')
    return rows, notes+['Таблица описывает оценку ошибок по группам прочтений до применения модели. Для сравнения после ApplyBQSR нужна отдельная оценка.']


def multiqc(text):
    reader = csv.DictReader(io.StringIO(text), delimiter='\t')
    if not reader.fieldnames or reader.fieldnames[0].lstrip('\ufeff').lower() != 'sample':
        raise ReportError('Нужна таблица multiqc_general_stats.txt с первой колонкой Sample')
    names = []
    rows = []
    for record in reader:
        name = record[reader.fieldnames[0]]
        if not name or None in record:
            raise ReportError('Некорректная строка MultiQC')
        names.append(name)
        for k in reader.fieldnames[1:]:
            value = record[k]
            if value is not None and value.strip() not in ('', 'NA','N/A','nan'):
                rows.append(metric(k, value, '', name))
    return rows, [f'Строк образцов в сводной таблице: {len(names)}. Числа приведены в шкале сводной таблицы MultiQC. Повторные показатели не суммируются.']


def fastqc_section(source):
    report = parse_report(source)
    metrics, missing = normalise(report)
    basic = metrics.get('basic') or {}
    rows = []
    for key,label,unit in [('total_sequences','Прочтений','прочтений'),('gc_percent','Содержание GC','%')]:
        if basic.get(key) is not None: rows.append(metric(label,basic[key],unit))
    if basic.get('sequence_length'):
        span=basic['sequence_length']
        rows.extend([metric('Минимальная длина',span['start'],'нт'),metric('Максимальная длина',span['end'],'нт')])
    return dict(tool='fastqc',name=LABELS['fastqc'],file=source.name,read_file=report.filename,
                sha256=report.artifact_sha256 or report.sha256,status='measured' if rows else 'insufficient_data',
                metrics=rows,notes=report.issues,missing_data=missing)


def interpret(inputs,scopes=None):
    parsers = {'qualimap': qualimap, 'markduplicates': markduplicates, 'bqsr': bqsr, 'multiqc': multiqc}
    sections = []
    for tool, source in inputs:
        if tool not in LABELS:
            raise ArgumentError('Неизвестный тип отчёта: '+tool)
        source = Path(source)
        if not source.is_file():
            raise ArgumentError('Отсутствует отчёт: '+str(source))
        if tool=='fastqc':
            section=fastqc_section(source)
            if scopes and source in scopes: section['scope']=scopes[source]
            sections.append(section)
            continue
        with source.open('rb') as stream:
            data = stream.read(64*1024*1024+1)
        if len(data)>64*1024*1024:
            raise ReportError('Текстовая таблица превышает 64 МиБ: '+source.name)
        rows, notes = parsers[tool](data.decode('utf-8-sig'))
        if not rows and tool not in ('bqsr','multiqc'):
            raise ReportError('Не распознаны показатели '+LABELS[tool]+': '+source.name)
        sections.append(dict(tool=tool, name=LABELS[tool], file=source.name, sha256=hashlib.sha256(data).hexdigest(),
                             status='measured' if rows else 'insufficient_data', metrics=rows, notes=notes))
    return dict(schema_version='1.0.0', analyzer_build=__build__, result_type='quality.assessment', sections=sections)


def text_report(result):
    # Older full cycles used the BAM read-group key in FastQC scopes and MultiQC
    # directory prefixes. Resolve them only for presentation of the saved result.
    phases = {'raw':'до обработки', 'trimmed':'после триммирования'}
    read_groups = {}
    multiqc_samples = {}
    for s in result['sections']:
        if s['tool'] != 'fastqc': continue
        scope = s.get('scope') or ''
        match = re.fullmatch(r'(J\d{4,})-(raw|trimmed)',scope)
        if not match: continue
        group, phase = match.groups()
        filename = s.get('read_file') or s['file']
        by_phase = read_groups.setdefault(group,{})
        by_phase.setdefault(phase,[]).append(filename)
        stem = s['file'].removesuffix('_fastqc.zip')
        multiqc_samples[scope+' | '+stem] = filename+' · '+phases[phase]

    def group_label(tool, group):
        if tool == 'bqsr' and group in read_groups:
            phases_used = read_groups[group]
            return ', '.join(phases_used.get('trimmed') or phases_used['raw'])
        if tool == 'multiqc':
            if group in multiqc_samples: return multiqc_samples[group]
            match = re.fullmatch(r'J\d{4,}-(raw|trimmed) \| (.+)',group)
            if match: return match.group(2)+' · '+phases[match.group(1)]
        return group

    lines = ['Оценка качества']
    for s in result['sections']:
        scope = s.get('scope') or ''
        filename = s['file']
        if s['tool']=='fastqc':
            filename = s.get('read_file') or filename
            match = re.fullmatch(r'J\d{4,}-(raw|trimmed)',scope)
            if match: scope = phases[match.group(1)]
        lines.append(' · '.join(part for part in (s['name'],scope,filename) if part))
        for v in s['metrics']:
            group = group_label(s['tool'],v['group'])
            lines.append('  '+(group+' · ' if group else '')+v['label']+' — '+str(v['value'])+' '+v['unit'])
        for note in s['notes']:
            prefix,sep,rest = note.partition(': ')
            lines.append(group_label('bqsr',prefix)+sep+rest if sep and s['tool']=='bqsr' else note)
    return '\n'.join(lines)+'\n'
