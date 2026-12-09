"""Contract v1: quantitative explanations, provenance and proposals, no execution.

The earlier analysis API is retained inside an explicit compatibility extension.
This module consumes its normalized tables; all rendered views use this object.
"""
from __future__ import annotations

import copy
import hashlib
import json
from pathlib import Path
from uuid import NAMESPACE_URL, uuid5

from ngsme_history.io import digest
from ngsme_history.validation import validate_result
from . import __version__, __build__
from .config import load_config
from .engine import analyze_reports, DECISIONS
from .metrics import MODULES, normalise, coverage_bounds
from .parser import Report, parse_report
from .variants import make_variant_plan

TEMPLATES_VERSION = '2.0.0'
SUPPORTED_VERSIONS = ('0.10.1', '0.11.2', '0.11.9', '0.12.1', '0.13.0')
SOURCE_PAGES = {'basic': (1, 'Basic Statistics'), 'quality': (2, 'Per Base Sequence Quality'),
                'sequence_quality': (3, 'Per Sequence Quality Scores'), 'base_content': (4, 'Per Base Sequence Content'),
                'gc': (5, 'Per Sequence GC Content'), 'n_content': (6, 'Per Base N Content'),
                'length': (7, 'Sequence Length Distribution'), 'duplication': (8, 'Duplicate Sequences'),
                'overrepresented': (9, 'Overrepresented Sequences'), 'adapter': (10, 'Adapter Content'),
                'kmer': (11, 'Kmer Content'), 'tile': (12, 'Per Tile Sequence Quality')}


def stable(*parts):
    return str(uuid5(NAMESPACE_URL, json.dumps(parts, ensure_ascii=False, sort_keys=True)))


def safe(value):
    if isinstance(value, str):
        return ''.join(c if (c.isprintable() or c in '\n\t') else ' ' for c in value)
    if isinstance(value, dict):
        return {safe(k): safe(v) for k, v in value.items()}
    if isinstance(value, list):
        return [safe(v) for v in value]
    return value


def descriptor(path, kind, project_root=None, identifier=None):
    p = Path(path).resolve()
    sha = digest(p)
    root = Path(project_root).resolve() if project_root else None
    location = ({'type': 'project_relative', 'path': p.relative_to(root).as_posix()}
                if root and root in p.parents else {'type': 'external', 'uri': p.as_uri()})
    import mimetypes
    return {'artifact_id': identifier or stable(kind, sha), 'kind': kind, 'location': location,
            'media_type': mimetypes.guess_type(p.name)[0] or 'application/octet-stream', 'producer_step_id': None,
            'size_bytes': p.stat().st_size, 'sha256': sha, 'availability': 'available' if location['type'] == 'project_relative' else 'external',
            'description': 'Материал FastQC Analyzer', 'extensions': {}}


def parameter(name, value, unit, basis, rationale, findings=(), constraints=()):
    return dict(name=name, value=value, unit=unit, basis=basis, rationale=rationale,
                finding_ids=list(findings), source_ids=['T1'], constraints=list(constraints))


def action(kind, reads, disposition, findings, rationale, *, method=None, params=(), blockers=(), tool='trimmomatic', version=None):
    return {'action_id': stable(kind, reads, disposition, findings), 'type': kind, 'target_reads': list(reads),
            'disposition': disposition, 'method': method, 'tool': {'name': tool, 'version': version} if method else None,
            'parameters': list(params), 'reason_finding_ids': list(findings), 'rationale': rationale,
            'alternatives': ['Сохранить исходные данные и проверить эффект на отдельной ветке.'],
            'execution_ready': bool(method) and not blockers and all(p['value'] is not None for p in params), 'blockers': list(blockers)}


def _summary(key, data, derived, cfg):
    """Scalar summary, assessment, observation, interpretation, alternatives, limits."""
    values, assessment, alt = {}, 'info', []
    limits = ['Агрегированные показатели не описывают каждое индивидуальное прочтение.']
    if key == 'basic':
        values = {k: v for k, v in data.items() if k != 'sequence_length'}
        values.update(min_length=data['sequence_length']['start'], max_length=data['sequence_length']['end'])
        obs = f"Прочтений: {data['total_sequences']}; длины {values['min_length']}–{values['max_length']} нт; GC {data['gc_percent']}%."
        interpretation = 'Это объём и характеристики прочтений, а не оценка достаточности покрытия генома.'
        if not data['total_sequences']:
            assessment, interpretation = 'ambiguous', 'Прочтения отсутствуют; анализ качества образца невозможен.'
    elif key == 'quality':
        values = dict(derived.get('quality', {}))
        values.update(maximum_median_q=max(r['median'] for r in data), minimum_q3=min((r['q3'] for r in data if r['q3'] is not None), default=None),
                      minimum_p90=min((r['p90'] for r in data if r['p90'] is not None), default=None))
        lo, hi = min(r['median'] for r in data), max(r['median'] for r in data)
        heterogeneous = any(r['median'] >= cfg['quality']['good_q'] and r['q1'] is not None and r['q1'] < cfg['quality']['recommend_q'] for r in data)
        assessment = 'ambiguous' if heterogeneous else 'positive' if lo >= cfg['quality']['consider_q'] else 'negative'
        obs = f'Медиана по бинам Q{lo:g}–Q{hi:g}; нижний квартиль минимум {values.get("minimum_q1")}; 10-й перцентиль минимум {values.get("minimum_p10")}. '
        interpretation = ('Хорошая медиана сочетается с плохим нижним квартилем: возможна подгруппа низкокачественных вызовов.' if heterogeneous else
                          'Выраженного снижения медианы в изученных позициях не обнаружено.' if assessment == 'positive' else
                          'Положение и протяжённость плохих участков разобраны в находках; локальный провал не равен плохому хвосту.')
        limits += ['Бины сохраняют разрешение FastQC; их границы не задают точную обрезку.', 'Нельзя получить долю Q30+ оснований или связать плохие позиции с теми же молекулами.']
    elif key == 'sequence_quality':
        total = sum(r['count'] for r in data)
        low = 100 * sum(r['count'] for r in data if r['quality'] < cfg['quality']['recommend_q']) / total
        maximum = max(r['count'] for r in data)
        modes = [r['quality'] for r in data if r['count'] == maximum]
        below_q20 = 100 * sum(r['count'] for r in data if r['quality'] < 20) / total
        values = {'reads_below_mean_q20_percent': below_q20, 'modal_mean_q': ', '.join(f'{v:g}' for v in modes), 'count': total}
        assessment = 'positive' if low == 0 else 'ambiguous'
        obs = f'Моды среднего качества прочтений: {values["modal_mean_q"]}; среднее ниже Q{cfg["quality"]["recommend_q"]}: {low:.3g}% прочтений.'
        interpretation = 'Оценивается распределение среднего качества целых прочтений; низкая подгруппа требует проверки.'
        limits += ['Это не доля отдельных оснований Q30+; средний Phred не даёт точную среднюю вероятность ошибки.']
    elif key == 'adapter':
        traces = derived.get('adapter', {}).get('traces', {})
        peak = derived.get('adapter', {}).get('max_single_adapter_percent')
        values = {'max_single_adapter_percent': peak}
        for label, trace in traces.items():
            values[label + ': final_percent'] = trace['final_percent']
            values[label + ': increase_percentage_points'] = trace['increase_percentage_points']
        assessment = 'ambiguous' if peak is None else 'positive' if peak < cfg['adapter']['consider_percent'] else 'negative'
        obs = 'Максимум отдельной отслеживаемой адаптерной сигнатуры: ' + (f'{peak:.4g}%' if peak is not None else 'не установлен') + '.'
        interpretation = 'Кривые показывают накопленную долю прочтений с каждой сигнатурой; категории не суммируются. Гомополимеры учитываются отдельно.'
        limits += ['Неизвестные адаптеры не исключены; название FastQC не устанавливает полный FASTA.', 'Позиция роста не является одинаковой длиной вставки каждой пары.']
    elif key == 'n_content':
        peak = max(r['percent'] for r in data)
        values = {'maximum_percent': peak}
        assessment = 'positive' if peak <= cfg['n_content']['notice_percent'] else 'negative'
        obs = f'Максимальная доля N по позициям: {peak:.4g}%.'
        interpretation = 'Это доля неопределённых вызовов в позиции; протяжённость и поддержка важнее одного пика.'
        limits += ['Число прочтений хотя бы с одним N и потери после фильтрации из этих данных не вычисляются.']
    elif key == 'length':
        values = derived.get('length', {})
        obs = f"Наблюдаемые длины {values.get('minimum')}–{values.get('maximum')} нт; коротких ниже {cfg['length']['short_bases']} нт: {values.get('short_percent_lower')}–{values.get('short_percent_upper')}%."
        interpretation = 'Переменные длины допустимы; границы интервальной гистограммы не заменяют точные экстремумы Basic Statistics.'
        limits += ['Не доказывает прежний тримминг; точные потери после обрезки по качеству неизвестны.']
    elif key == 'base_content':
        peak = max(max(abs(r['A'] - r['T']), abs(r['G'] - r['C'])) for r in data)
        values = {'max_complement_difference': peak}
        assessment = 'positive' if peak <= cfg['diagnostic']['base_imbalance_percent'] else 'ambiguous'
        obs = f'Максимальная разность A/T либо G/C: {peak:.4g} процентного пункта.'
        interpretation = 'Сравниваются комплементарные основания, а не обязательные 25% каждого основания. HEADCROP по одному смещению не предлагается.'
        alt = ['Random priming, tagmentation, отбор библиотеки или биологический состав.']
    elif key == 'gc':
        values = derived.get('gc', {})
        obs = f"Средний GC по распределению: {values.get('mean_gc_percent', 0):.4g}%; мода {values.get('modal_gc_percent')}%."
        interpretation = 'Форма и пики описывают распределение GC прочтений. Вид организма и загрязнение по одному графику не устанавливаются.'
        alt = ['Состав генома, выраженность транскриптов, смесь организмов, захват или амплификация отдельных локусов.']
        limits += ['Теоретическая кривая FastQC не экспортирована; её тест нормальности здесь не воспроизведён.']
    elif key == 'duplication':
        values = {'estimated_duplicate_percent': data['estimated_duplicate_percent']}
        assessment = 'ambiguous' if data['estimated_duplicate_percent'] > cfg['diagnostic']['duplication_percent'] else 'info'
        obs = f"Оценка повторяемости: {data['estimated_duplicate_percent']:.4g}%; расчёт: {data['method']}."
        interpretation = 'Повторяемость зависит от библиотеки и глубины. Обычное обрезание не устраняет дубликаты.'
        alt = ['PCR-повторы, высокое покрытие, биологические повторы и выраженные транскрипты.']
    elif key == 'overrepresented':
        values = {'sequence_count': len(data), 'maximum_percent': max((r['percent'] for r in data), default=0)}
        assessment = 'ambiguous' if data else 'positive'
        obs = f"В таблице {len(data)} высокопредставленных последовательностей; максимум {values['maximum_percent']:.4g}% прочтений."
        interpretation = 'Пустая таблица означает отсутствие последовательностей выше критериев модуля, а не отсутствие самого модуля. Possible Source — гипотеза.'
        alt = ['Технические последовательности либо ожидаемо частые биологические молекулы.']
        limits += ['Автоматическое удаление всех частых последовательностей не обосновано.']
    elif key == 'tile':
        values = {'minimum_deviation_q': min(r['deviation_q'] for r in data),
                  'affected_bins': sum(r['deviation_q'] < -cfg['diagnostic']['tile_deviation_q'] for r in data),
                  'tile_count': len({r['tile'] for r in data})}
        assessment = 'negative' if values['affected_bins'] else 'positive'
        obs = f"Минимальное отклонение тайла: {values['minimum_deviation_q']:.4g} Q; выраженных отклонений в {values['affected_bins']} парах тайл/бин."
        interpretation = 'Значения — разность со средним по позиции, а не отрицательный абсолютный Phred. Автоматическая обрезка концов не назначается.'
        alt = ['Временный эффект цикла либо пространственная неоднородность; конкретная неисправность не доказана.']
    else:
        values = {'reported_kmers': len(data), 'maximum_enrichment': max((r['maximum_enrichment'] for r in data), default=None)}
        assessment = 'ambiguous' if data else 'info'
        obs = f"Представлено k-меров: {len(data)}; максимальное Obs/Exp: {values['maximum_enrichment']}."
        interpretation = 'Позиционное обогащение может быть связано с библиотекой или техническими последовательностями; само по себе не идентифицирует адаптер.'
        limits += ['Kmer Content не обязателен в современных отчётах; приведена только экспортированная выборка.']
    return values, assessment, obs, interpretation, alt, limits


def detail_text(old):
    values, region = old['values'], old['region']
    location = f"Позиции {region['start']}–{region['end']} ({region['bases']} нт, {region['bins']} бинов). " if region else ''
    if old['code'] == 'LOW_QUALITY_TAIL':
        bounds = values['tail_coverage_bounds']
        support = (f"До последней позиции доходит {bounds['lower_percent']:.3g}–{bounds['upper_percent']:.3g}% прочтений "
                   f"({bounds['lower_reads']:g}–{bounds['upper_reads']:g})." if bounds else 'Поддержка конечной позиции неизвестна.')
        return location + f"Минимальная медиана Q{values['minimum_median_q']:g}; порог рассмотрения Q{values['median_threshold_q']:g}. " + support + ' Обрезка должна оценивать качество каждого рида; граница бина не является командой CROP.'
    if old['code'] == 'N_CONTENT':
        return location + f"Максимум N: {values['maximum_percent']:.3g}% позиционных вызовов. " + ('Участок совпадает с плохим хвостом.' if values['overlaps_low_quality_tail'] else 'Совпадение с плохим хвостом не установлено.') + ' Доля ридов с N неизвестна.'
    if old['code'] == 'ADAPTER_SIGNAL':
        return f"Наибольшая отдельная кумулятивная кривая достигает {values['max_single_adapter_percent']:.4g}% прочтений. Объединённая доля разных адаптеров не вычислялась; нужен подтверждённый источник адаптерных последовательностей."
    if old['code'] == 'OVERREPRESENTED_SEQUENCE':
        return f"Последовательность {values['sequence']}; {values['count']:g} прочтений, {values['percent']:.4g}%; предполагаемый источник: {values['possible_source']}. Возможна биологическая причина; массовое удаление не предлагается."
    if old['code'] == 'LOCAL_OR_GLOBAL_LOW_QUALITY':
        return location + f"Минимальная медиана Q{values['minimum_median_q']:g}. Проверьте локализацию и восстановление качества; одинаковая обрезка всего хвоста не обоснована этим провалом."
    readable = [f'{k}: {v:.4g}' if isinstance(v, (int, float)) and not isinstance(v, bool) else f'{k}: {v}'
                for k, v in values.items() if isinstance(v, (int, float, str)) and not isinstance(v, bool)]
    return location + '; '.join(readable) + '. ' + old['explanation']


def analyze(r1, r2=None, *, mode=None, sample_id=None, metadata=None, config=None, dataset_id=None,
            education='suggest', variants=None, trimmer='fastp', figures_dir=None, project_root=None, artifact_ids=None,
            execution_tool='trimmomatic'):
    cfg = load_config(overrides=config) if config else load_config()
    reports = [x if isinstance(x, Report) else parse_report(x, cfg) for x in (r1, r2) if x is not None]
    legacy = analyze_reports(reports[0], reports[1] if len(reports) > 1 else None, mode=mode, sample_id=sample_id, metadata=metadata, config=cfg)
    ctx = legacy['analysis_context']
    md = ctx['metadata']
    if dataset_id and md.get('dataset_id') and dataset_id != md['dataset_id']:
        from .errors import ArgumentError
        raise ArgumentError('dataset-id противоречит metadata.dataset_id')
    dataset_id = dataset_id or md.get('dataset_id')
    sides = ['SE'] if ctx['mode'] == 'se' else ['R1', 'R2']
    report_map = dict(zip(sides, reports))
    sources = []
    from urllib.parse import quote
    for key, (number, name) in SOURCE_PAGES.items():
        sources.append({'source_id': 'F.' + key, 'title': 'FastQC: ' + name,
                        'uri': 'https://www.bioinformatics.babraham.ac.uk/projects/fastqc/Help/3%20Analysis%20Modules/' + quote(str(number) + ' ' + name + '.html'),
                        'accessed_at': None, 'applicability': 'Семантика модуля; числовые пороги NGSMe — проектные эвристики.'})
    sources.append({'source_id': 'T1', 'title': 'Trimmomatic README', 'uri': 'https://github.com/usadellab/Trimmomatic',
                    'accessed_at': None, 'applicability': 'SLIDINGWINDOW, MINLEN, ILLUMINACLIP; версия установленного инструмента требует проверки.'})
    result = dict(schema_version='1.0.0', result_type='fastqc.analysis', title='FastQC Analyzer — ' + legacy['sample_id'], language='ru',
                  summary='', completeness='complete', context={'sample_id': legacy['sample_id'], 'dataset_id': dataset_id,
                  'mode': ctx['mode'], 'metadata': md, 'metadata_origins': {k: md.get('origins', {}).get(k, 'user') for k in md if k != 'origins'},
                  'unknown_fields': [k for k in ('platform', 'library_type', 'study_type', 'downstream_application', 'data_state') if k not in md],
                  'assumptions': ctx['assumptions'], 'pairing_basis': ctx['pairing_basis']},
                  provenance={'analyzer_version': __version__, 'ruleset_version': cfg['ruleset_version'], 'templates_version': TEMPLATES_VERSION,
                              'input_artifact_ids': [], 'config_artifact_id': None, 'config_sha256': ctx['config_sha256'],
                              'resolved_config': cfg, 'extensions': {'ngsme.build': __build__, 'ngsme.fastqc_versions': legacy['fastqc_version']}},
                  module_assessments=[], metrics=[], findings=[], preprocessing_plan=None, educational_experiments=[], narrative_blocks=[],
                  figures=[], limitations=list(dict.fromkeys(ctx['limitations'] + legacy['warnings'])), sources=sources,
                  extensions={'ngsme.artifacts': [], 'ngsme.normalized_tables': {}, 'ngsme.rules': [], 'ngsme.legacy': legacy})
    artifacts = result['extensions']['ngsme.artifacts']
    mapped_findings = {}
    for side in sides:
        report = report_map.get(side)
        input_id, member = None, None
        if report:
            original = Path(report.source)
            if original.is_dir():
                original = original / report.data_member
            if original.is_file():
                item = descriptor(original, 'fastqc.input', project_root, (artifact_ids or {}).get(side))
                input_id = item['artifact_id']
                artifacts.append(item)
            else:
                input_id = stable('in-memory-report', side, report.sha256)
                result['limitations'].append(side + ': объект Report не связан с доступным файлом; публикация требует регистрации источника.')
            result['provenance']['input_artifact_ids'].append(input_id)
            member = report.data_member if original.suffix.lower() == '.zip' else None
            normalized = copy.deepcopy(legacy['reads'][side]['metrics'])
            for positional in ('quality', 'adapter', 'n_content', 'base_content', 'tile'):
                for row in normalized.get(positional) or []:
                    row['coordinate_system'] = 'read_1based_inclusive'
            result['extensions']['ngsme.normalized_tables'][side] = normalized
            result['extensions'].setdefault('ngsme.raw_modules', {})[side] = {n: {'columns': m.columns, 'rows': m.rows, 'annotations': m.annotations} for n, m in report.modules.items()}
        for key, name in MODULES.items():
            module = report.modules.get(name) if report else None
            data = legacy['reads'].get(side, {}).get('metrics', {}).get(key)
            evidence = [{'artifact_id': input_id, 'member': member, 'module': name, 'column': None, 'region': None,
                         'selector': 'module table'}] if input_id else []
            invalid = any(x['side'] == side and x['module'] == name and x['reason'] != 'Модуль отсутствует' for x in legacy['missing_data'])
            availability = ('missing' if module is None else 'invalid' if data is None or invalid else 'present')
            if module is None and name in md.get('disabled_modules', []):
                availability = 'disabled'
            if report and report.version not in SUPPORTED_VERSIONS:
                availability = 'unsupported' if module else availability
            fid = stable(report.sha256 if report else 'missing', side, key, cfg, md)
            mids = []
            if availability == 'present':
                values, assessment, observation, interpretation, alternatives, limits = _summary(key, data, legacy['reads'][side]['derived_metrics'], cfg)
                if key == 'gc' and md.get('expected_gc') is not None:
                    values = dict(values, expected_gc_percent=md['expected_gc'],
                                  mean_expected_difference_percentage_points=values['mean_gc_percent'] - md['expected_gc'])
                    observation += f" Указанный ожидаемый GC: {md['expected_gc']:g}%; разность со средним распределения {values['mean_expected_difference_percentage_points']:.4g} п.п."
                    limits += ['Ожидаемый GC предоставлен в метаданных; сравнение с распределением ридов зависит от библиотеки и не доказывает загрязнение.']
                for field, value in values.items():
                    mid = stable(fid, field)
                    unit = ('percentage_points' if 'difference' in field or 'percentage_points' in field else '%' if 'percent' in field or field == 'gc_percent' else
                            'Phred difference' if 'deviation_q' in field else 'Phred' if field.endswith('_q') or field in ('minimum_q1', 'minimum_q3', 'minimum_p10', 'minimum_p90') else
                            'nt' if 'length' in field or field in ('minimum', 'maximum', 'short_threshold_bases') else 'count' if 'count' in field or field in ('total_sequences', 'filtered_sequences', 'reported_kmers', 'affected_bins') else 'text')
                    denominator = ('position calls' if key == 'n_content' else 'covered coordinates' if field.startswith('positions_') else
                                   'A+C+G+T bases (N excluded)' if key == 'basic' and field == 'gc_percent' else
                                   'GC percent within each read; distribution weighted by read count' if key == 'gc' else 'reads') if unit == '%' else None
                    result['metrics'].append(dict(metric_id=mid, name=field, read=side, value=value, unit=unit, denominator=denominator,
                        method='reported' if key == 'basic' else 'derived', calculation='Сводка экспортированной таблицы; правило NGSMe.' + key,
                        region=None, evidence=evidence, extensions={}))
                    mids.append(mid)
                strength = 'direct'
            else:
                assessment, strength, observation = 'info', 'insufficient', f'{name}: {availability}.'
                interpretation = 'Данных для подтверждённой оценки этого модуля нет; отсутствие не является нулевым сигналом.'
                alternatives, limits = [], [x['reason'] for x in legacy['missing_data'] if x['side'] == side and x['module'] == name]
                if availability == 'unsupported':
                    limits.append('Версия FastQC не входит в проверенную матрицу; таблица сохранена без подтверждения интерпретации.')
            finding = dict(finding_id=fid, module_key=key, read=side, assessment=assessment, severity='info' if assessment in ('positive', 'info') else 'minor',
                           evidence_strength=strength, observation=observation, interpretation=interpretation, alternatives=alternatives,
                           limitations=limits, metric_ids=mids, evidence=evidence, rule_ids=['NGSME.' + key + '.2'], source_ids=['F.' + key],
                           effect_on_decision='См. операции preprocessing_plan; статус FastQC не является решением.')
            result['findings'].append(finding)
            assessment_obj = dict(module_key=key, name=name, read=side, availability=availability, fastqc_status=module.status if module else None,
                                  finding_ids=[fid], figure_ids=[], summary=observation + ' ' + interpretation)
            result['module_assessments'].append(assessment_obj)
            for old in legacy['findings']:
                if old['side'] == side and old['source'] == name and availability == 'present':
                    new_id = stable(fid, old['code'], old['id'])
                    mapped_findings[old['id']] = new_id
                    ev = copy.deepcopy(evidence)
                    if old['region']:
                        ev[0]['region'] = {k: old['region'][k] for k in ('start', 'end')}
                        ev[0]['region']['coordinate_system'] = 'read_1based_inclusive'
                    detail = dict(finding, finding_id=new_id, assessment='negative' if old['code'] in ('LOW_QUALITY_TAIL', 'ADAPTER_SIGNAL', 'N_CONTENT', 'TILE_QUALITY') else 'ambiguous',
                                  severity='major' if old['severity'] == 'high' else 'minor', observation=old['explanation'],
                                  interpretation=detail_text(old), evidence=ev,
                                  effect_on_decision='; '.join(r['summary'] for r in legacy['recommendations'] if old['id'] in r['finding_ids']))
                    result['findings'].append(detail)
                    assessment_obj['finding_ids'].append(new_id)
        if report:
            for name, module in report.modules.items():
                if name not in MODULES.values():
                    result['module_assessments'].append(dict(module_key='unknown.' + name, name=name, read=side, availability='unsupported',
                                                            fastqc_status=module.status, finding_ids=[], figure_ids=[], summary='Неизвестный модуль сохранён без интерпретации.'))
    required_missing = [m for m in legacy['missing_data'] if m['required_for_decision']]
    unsupported = not ctx['supported'] or any(r.version not in SUPPORTED_VERSIONS for r in reports)
    zero = any(r['metrics']['basic'] and r['metrics']['basic']['total_sequences'] == 0 for r in legacy['reads'].values())
    pair_bad = ctx['mode'] == 'pe' and (len(reports) < 2 or any(m['side'] == 'R1/R2' for m in required_missing))
    for old in legacy['findings']:
        if old['code'] == 'PAIR_ASYMMETRY':
            key = next(k for k, name in MODULES.items() if name == old['source'])
            evidence = [e for f in result['findings'] if f['module_key'] == key for e in f['evidence']]
            result['findings'].append(dict(finding_id=stable('pair', old['values'], cfg), module_key=key, read='sample', assessment='ambiguous', severity='minor',
                evidence_strength='direct', observation=f"R1: {old['values']['R1']:.4g}; R2: {old['values']['R2']:.4g}; разность {old['values']['absolute_difference']:.4g} {old['units']['absolute_difference']}.",
                interpretation=old['explanation'], alternatives=['Разная сохранность качества сторон пары или распределение вставок.'],
                limitations=['Один список операций Trimmomatic PE влияет на обе стороны; синхронизация пар здесь не проверена.'],
                metric_ids=[], evidence=evidence, rule_ids=['NGSME.' + key + '.2'], source_ids=['F.' + key], effect_on_decision='Использовать явно указанные стороны в согласованном PE-плане.'))
    signals = [r for r in legacy['recommendations']
               if r['type'] in ('ADAPTER_TRIMMING', 'QUALITY_TRIMMING', 'N_FILTERING')
               and any(f in mapped_findings for f in r['finding_ids'])]
    decision = ('INSUFFICIENT_DATA' if unsupported or zero or pair_bad else 'RECOMMENDED' if any(r['strength'] == 'RECOMMENDED' for r in signals)
                else 'CONSIDER' if signals else 'INSUFFICIENT_DATA' if required_missing else 'NOT_INDICATED')
    result['completeness'] = 'unsupported' if unsupported else 'unavailable' if zero else 'partial' if any(m['availability'] != 'present' for m in result['module_assessments']) or pair_bad else 'complete'
    legacy['decision'], legacy['summary'] = decision, DECISIONS[decision]
    if variants is not None:
        legacy['variant_plan'] = make_variant_plan(legacy, variants, trimmer)
    # Missing platform/library makes an educational modification less certain, never silently WGS.
    safe_profile = md.get('platform', '').lower().startswith('illumina') and md.get('study_type', '').lower() in ('wgs', 'wes') and not ctx['specialised_library']
    safe_profile = safe_profile and md.get('data_state', 'raw').lower() in ('raw', 'original', 'unprocessed')
    actions = []
    from .variants import TRIMMERS, QUALITY_METHODS
    if execution_tool not in TRIMMERS:
        from .errors import ArgumentError
        raise ArgumentError('Неизвестный исполнитель обработки')
    known_tool = md.get('trimmer_version') in ('0.39', '0.40', '0.41') if execution_tool == 'trimmomatic' else bool(md.get('trimmer_version'))
    common_blocks = [] if known_tool else ['Версия и возможности установленного инструмента не подтверждены.']
    if unsupported or pair_bad or zero:
        common_blocks += ['Неподдержанный контекст, неполная пара или нулевые данные.']
    for kind, key in (('ADAPTER_TRIMMING', 'adapter'), ('QUALITY_TRIMMING', 'quality'), ('N_FILTERING', 'n_content')):
        recs = [r for r in signals if r['type'] == kind]
        fids = [mapped_findings[f] for r in recs for f in r['finding_ids'] if f in mapped_findings]
        if not fids:
            fids = [m['finding_ids'][0] for m in result['module_assessments'] if m['module_key'] == key and m['finding_ids']]
        missing = any(m['module_key'] == key and m['availability'] != 'present' for m in result['module_assessments'])
        disposition = 'recommended' if any(r['strength'] == 'RECOMMENDED' for r in recs) else 'consider' if recs else 'blocked' if missing else 'not_indicated'
        params, method, blockers = [], None, []
        rationale = ' '.join(r['explanation'] for r in recs) or ('Недоступны необходимые данные.' if missing else 'Существенный сигнал этой операции не обнаружен в доступных таблицах.')
        if recs:
            blockers = list(common_blocks)
            if kind == 'QUALITY_TRIMMING':
                method = QUALITY_METHODS[execution_tool]
                params = [parameter('window_size', cfg['variants']['window_size'], 'nt', 'policy', 'Стартовое окно проекта; размер не вычислен из графика.', fids),
                          parameter('quality_threshold', cfg['variants']['tail_quality'], 'Phred', 'policy', 'Стартовый компромисс качества и сохранения длины; сравнить после обработки.', fids)]
                if execution_tool not in ('fastp', 'trimmomatic'):
                    params = [p for p in params if p['name'] != 'window_size']
                if ctx['mode'] == 'pe':
                    rationale += ' В выбранном PE-профиле качество обрабатывается с обеих сторон, включая более качественный mate.'
                if execution_tool == 'trim-galore' and not any(r['type']=='ADAPTER_TRIMMING' for r in signals):
                    blockers.append('Trim Galore в этом профиле дополнительно удаляет адаптеры; для обработки только качества выберите другую программу.')
            elif kind == 'ADAPTER_TRIMMING':
                method = 'ILLUMINACLIP'
                confirmed = False
                if md.get('adapter_fasta'):
                    from .errors import ArgumentError
                    try:
                        fasta = Path(md['adapter_fasta'])
                        if fasta.stat().st_size > 1024 * 1024:
                            raise ValueError('FASTA слишком велик')
                        lines = fasta.read_text('utf-8').splitlines()
                        if not lines or not lines[0].startswith('>') or not any(l and not l.startswith('>') for l in lines):
                            raise ValueError('Нет последовательностей FASTA')
                        if any(set(l.upper()) - set('ACGTN') for l in lines if l and not l.startswith('>')):
                            raise ValueError('Неподдержанные символы в адаптерах')
                        fasta_item = descriptor(fasta, 'adapters.fasta', project_root, md.get('adapter_artifact_id'))
                        if md.get('adapter_sha256') and md['adapter_sha256'] != fasta_item['sha256']:
                            raise ValueError('Хеш FASTA не совпадает')
                        artifacts.append(fasta_item)
                        md['adapter_artifact_id'], md['adapter_sha256'] = fasta_item['artifact_id'], fasta_item['sha256']
                        confirmed = True
                    except (OSError, ValueError) as e:
                        raise ArgumentError('Не подтверждён FASTA адаптеров: ' + str(e)) from e
                params = [parameter('adapter_artifact_id', md.get('adapter_artifact_id'), None, 'user', 'Нужен явно подтверждённый FASTA и его хеш.', fids)]
                for name, val in (('seed_mismatches', 2), ('palindrome_clip_threshold', 30), ('simple_clip_threshold', 10)):
                    params.append(parameter(name, val, None, 'policy', 'Стартовый профиль ILLUMINACLIP, не оценка оптимума.', fids))
                if not confirmed:
                    blockers.append('Не зарегистрирован подтверждённый FASTA адаптеров с SHA-256; метки FastQC недостаточно.')
                if execution_tool == 'fastp':
                    method = 'adapter_fasta' if confirmed else 'adapter_auto'
                    params = [parameter('adapter_policy', 'provided' if confirmed else 'auto', None, 'policy', 'Явный профиль fastp; автоопределение не доказывает идентичность адаптера.', fids)]
                    if not confirmed: blockers = [b for b in blockers if not b.startswith('Не зарегистрирован')]
                elif execution_tool == 'sickle-trim':
                    blockers.append('Sickle не поддерживает удаление адаптеров.')
                elif execution_tool in ('cutadapt','bbduk','trim-galore'):
                    method = {'cutadapt':'adapter_fasta','bbduk':'ktrim=r','trim-galore':'adapter_auto'}[execution_tool]
                    params = [p for p in params if p['name']=='adapter_artifact_id']
                    if execution_tool == 'trim-galore' and not confirmed:
                        params = [parameter('adapter_policy','auto',None,'policy','Явно выбранное автоопределение Trim Galore.',fids)]
                        blockers = [b for b in blockers if not b.startswith('Не зарегистрирован')]
            else:
                blockers += ['FastQC не задаёт число N в каждом риде; отдельный проверенный метод N-фильтрации не выбран.']
            if blockers:
                disposition = 'blocked'
        actions.append(action(kind, sides, disposition, fids, rationale, method=method, params=params, blockers=blockers, tool=execution_tool, version=md.get('trimmer_version')))
    if md.get('minimum_length') is not None:
        fids = [m['finding_ids'][0] for m in result['module_assessments'] if m['module_key'] == 'length']
        actions.append(action('LENGTH_FILTERING', sides, 'consider', fids, 'Минимальная длина задана пользователем; совместимость с downstream требует проверки.',
                              method={'trimmomatic':'MINLEN','fastp':'length_required','cutadapt':'minimum_length','bbduk':'minlen','sickle-trim':'length_threshold','trim-galore':'length'}[execution_tool],
                              params=[parameter('minimum_length', md['minimum_length'], 'nt', 'user', 'Явная политика пользователя; не универсальный порог.', fids)], blockers=common_blocks, tool=execution_tool, version=md.get('trimmer_version')))
    else:
        result['limitations'].append('MINLEN для основной обработки не назначен: нет согласованного порога и downstream-стратегии.')
    investigations = [r for r in legacy['recommendations'] if r['type'] == 'INVESTIGATION']
    for rec in investigations:
        fids = [mapped_findings[f] for f in rec['finding_ids'] if f in mapped_findings]
        actions.append(action('INVESTIGATION', sides if rec['side'] == 'R1/R2' else [rec['side']], 'consider', fids, rec['explanation']))
    if decision == 'NOT_INDICATED':
        actions.append(action('NO_ACTION', sides, 'recommended', [], 'Сохранить основные данные без дополнительной обработки по исследованным показателям.'))
    result['preprocessing_plan'] = {'proposal_id': stable('main-proposal', legacy['sample_id'], cfg, md, decision), 'decision': decision,
                                   'pipeline_readiness': 'blocked' if unsupported or pair_bad or zero or decision == 'INSUFFICIENT_DATA' else 'caution' if any(a['disposition'] == 'blocked' for a in actions) or result['completeness'] != 'complete' else 'ready',
                                   'rationale': DECISIONS[decision], 'actions': actions}
    if education == 'suggest' and decision == 'NOT_INDICATED':
        operations = []
        if safe_profile:
            operations = [action('QUALITY_TRIMMING', sides, 'consider', [], 'Учебное сравнение с неизменённым контролем, не обещание улучшения.', method=QUALITY_METHODS[execution_tool],
                                 params=[parameter('window_size', 4, 'nt', 'policy', 'Фиксированный фон сравнения.'), parameter('quality_threshold', 20, 'Phred', 'policy', 'Изменяемый фактор учебного опыта.')],
                                 blockers=common_blocks, tool=execution_tool, version=md.get('trimmer_version'))]
            if execution_tool not in ('fastp','trimmomatic'):
                operations[0]['parameters']=[p for p in operations[0]['parameters'] if p['name']!='window_size']
            if execution_tool=='trim-galore':
                operations[0]['execution_ready']=False
                operations[0]['blockers'].append('Учебная обработка только качества не поддержана этим профилем Trim Galore.')
        result['educational_experiments'].append({'proposal_id': stable('education', legacy['sample_id'], cfg, md), 'purpose': 'educational', 'baseline_dataset_id': dataset_id,
            'baseline_description': 'Исходные данные без дополнительного trimming.',
            'hypothesis': 'Изменение порога качества может изменить сохранённые основания и распределение длин.' if safe_profile else 'Изучить взаимосвязь длины, качества и покрытия бинов без изменения данных.',
            'changed_factor': 'quality_threshold (контроль без обработки против Q20)' if safe_profile else 'только способ рассмотрения существующих таблиц',
            'operations': operations, 'expected_effect': 'Гипотеза; улучшение и доля потерь заранее неизвестны.',
            'metrics_to_compare': ['reads retained', 'bases retained', 'length distribution', 'paired/unpaired counts', 'quality distribution', 'adapter signal', 'downstream metrics only if executed'],
            'constraints': ['Обработка по исследованным показателям не требуется. Это изучение влияния параметра, а не доказанное улучшение.',
                            'Отдельная ветка, неизменяемый baseline, один ограниченный опыт; рост среднего Q или N50 не доказывает лучшую сборку.'] + ([] if safe_profile else ['Платформа/профиль для модификации не подтверждены; предложено изучение без обработки.']),
            'requires_separate_branch': True, 'execution_ready': bool(operations) and all(a['execution_ready'] for a in operations) and dataset_id is not None})
    if variants is not None:
        plan = legacy['variant_plan']
        for variant in plan['variants']:
            params = [parameter(k, v, 'Phred' if k == 'quality_threshold' else 'nt', 'policy', variant['rationale'])
                      for k, v in variant['parameters'].items() if k in ('quality_threshold', 'minimum_length') or k == 'window_size' and trimmer in ('fastp', 'trimmomatic')]
            result['educational_experiments'].append({'proposal_id': variant['id'], 'purpose': 'educational', 'baseline_dataset_id': dataset_id,
                'baseline_description': 'Те же исходные прочтения для каждого варианта.', 'hypothesis': variant['rationale'], 'changed_factor': 'Многофакторная сетка: quality_threshold и minimum_length.',
                'operations': [action('QUALITY_TRIMMING', sides, 'consider', [], variant['rationale'], method='legacy_variant_grid', params=params,
                                      blockers=['Выполнение требует явного решения NGSMe и проверки установленного инструмента.'], tool=trimmer)],
                'expected_effect': 'Не проверен; центральный вариант — исходная гипотеза.', 'metrics_to_compare': ['reads retained', 'bases retained', 'lengths', 'quality', 'adapter signal', 'paired/unpaired counts'],
                'constraints': variant['limitations'], 'requires_separate_branch': True, 'execution_ready': False})
    result['summary'] = DECISIONS[decision] + (' Основные данные сохраняются без обработки; учебные предложения приведены отдельно.' if decision == 'NOT_INDICATED' else '')
    from importlib.resources import files
    catalog = json.loads(files('fastqc_analyzer').joinpath('rule_catalog.json').read_text('utf-8'))
    for key in MODULES:
        result['extensions']['ngsme.rules'].append({'rule_id': 'NGSME.' + key + '.2', 'version': '2.0.0', 'module': MODULES[key],
            'applies_to': 'short Illumina; profile caveats in context', 'requires': [MODULES[key]],
            'condition': catalog[key],
            'thresholds': cfg.get({'n_content': 'n_content', 'adapter': 'adapter', 'quality': 'quality', 'length': 'length'}.get(key, 'diagnostic'), {}),
            'limitations': 'Project heuristics, not calibrated probabilities; no individual-read inference.', 'source_ids': ['F.' + key]})
    if figures_dir:
        from .figures import create_figures
        create_figures(result, figures_dir, project_root)
    def block(kind, title, text, fids=(), figureids=(), sourceids=()):
        result['narrative_blocks'].append(dict(block_id=stable(kind, title, len(result['narrative_blocks'])), kind=kind, title=title, text=text,
            order=len(result['narrative_blocks']), finding_ids=list(fids), figure_ids=list(figureids), source_ids=list(sourceids)))
    block('purpose', 'Цель контроля качества', 'Описать свойства прочтений и проверить основания для предварительной обработки; пригодность для сборки этим не доказана.')
    block('method', 'Методика', 'Детерминированные правила по экспортированным таблицам FastQC. Исходные FASTQ не читались; порядок и синхронность пар не проверены.')
    for m in result['module_assessments']:
        details = [f for f in result['findings'] if f['finding_id'] in m['finding_ids']]
        narrative = '\n'.join(f['observation'] + ' ' + f['interpretation'] + '\n' +
                              ' '.join('Альтернатива: ' + a for a in f['alternatives']) + '\n' +
                              ' '.join('Ограничение: ' + a for a in f['limitations']) for f in details) or m['summary']
        block('observations', m['read'] + ' — ' + m['name'], narrative, m['finding_ids'], m['figure_ids'])
    for f in result['findings']:
        if f['read'] == 'sample':
            block('interpretation', 'Сравнение R1/R2', f['observation'] + ' ' + f['interpretation'], [f['finding_id']], sourceids=f['source_ids'])
    block('decision', 'Предложение обработки', result['summary'] + '\n' + '\n'.join(a['rationale'] + ' ' + '; '.join(a['blockers']) for a in actions))
    for a in actions:
        for p in a['parameters']:
            block('interpretation', 'Параметр ' + p['name'], f"{p['value']} {p['unit'] or ''}; основание {p['basis']}. {p['rationale']}", p['finding_ids'], sourceids=p['source_ids'])
    for exp in result['educational_experiments']:
        block('next_steps', 'Учебное предложение', exp['hypothesis'] + ' ' + ' '.join(exp['constraints']))
    block('limitations', 'Ограничения', '\n'.join(result['limitations']))
    result = safe(result)
    validate_result(result)
    return result
