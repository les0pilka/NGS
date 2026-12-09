"""Descriptive and provenance-verified QC comparisons, without rerunning FastQC."""
import copy
from pathlib import Path

from . import __version__, __build__
from ngsme_history.io import read_json, digest
from .errors import ArgumentError
from .explain import descriptor, stable
from .figures import series, svg_plot
from .reporting import atomic_write, json_text
from .rendering import render
from ngsme_history.validation import validate_result


def read_analysis(path, dataset_id):
    value = read_json(path)
    validate_result(value)
    if value['result_type'] != 'fastqc.analysis' or value['context']['dataset_id'] != dataset_id:
        raise ArgumentError('JSON анализа не соответствует указанному ID набора')
    return value


def read_stats(path, dataset_id, mode):
    if path is None: return None
    value = read_json(path)
    if value.get('schema_version') != '1.0.0' or value.get('dataset_id') != dataset_id or value.get('mode') != mode:
        raise ArgumentError('Статистика не соответствует ID/режиму набора')
    required = {'SE'} if mode == 'se' else {'R1', 'R2'}
    if not required <= value.get('files', {}).keys() or set(value.get('qc_scope', [])) != required:
        raise ArgumentError('Статистика не содержит нужные роли QC')
    for f in value.get('files', {}).values():
        if any(type(f.get(k)) is not int or f[k] < 0 for k in ('reads', 'bases')):
            raise ArgumentError('Недопустимые точные количества')
    if value['total_reads'] != sum(f['reads'] for f in value['files'].values()) or value['total_bases'] != sum(f['bases'] for f in value['files'].values()):
        raise ArgumentError('Итоги статистики не согласованы')
    if mode == 'pe' and (not value.get('pairs_verified') or value.get('pairs') != value['files']['R1']['reads'] or
            any(value['files']['R1'].get(k) != value['files']['R2'].get(k) for k in ('reads','ordered_ids_sha256'))):
        raise ArgumentError('Статистика не подтверждает идентичность и порядок пар')
    return value


def relationship(project, step_id, before_id, after_id):
    fallback = {'kind': 'descriptive', 'processing_step_id': None,
                'description': 'Описательное сравнение: происхождение не подтверждено; различия не приписываются обработке.'}
    if not project or not step_id: return fallback
    if not (Path(project)/'project_history.jsonl').is_file():
        raise ArgumentError('История происхождения не найдена')
    from ngsme_history import History
    state = History(project).read(verify=True)[0]
    start, end = state.steps.get(step_id), state.finished.get(step_id)
    dataset = state.datasets.get(after_id)
    if not start or not end or end['payload']['status'] != 'succeeded' or start['payload']['step_key'] != 'reads.trim':
        raise ArgumentError('Нет успешного связующего шага триммирования')
    if before_id not in start['payload']['input_dataset_ids'] or not dataset or before_id not in dataset['payload']['parent_dataset_ids']:
        raise ArgumentError('История не подтверждает связь наборов с обработкой')
    if step_id not in dataset['payload']['context'].get('producer_step_ids', [dataset['payload']['context'].get('producer_step_id')]):
        raise ArgumentError('Набор не произведён указанным шагом')
    return {'kind': 'before_after', 'processing_step_id': step_id,
            'description': 'До/после обработки: происхождение подтверждено зарегистрированными наборами и успешным шагом истории.'}


def compare(before, after, before_id, after_id, *, before_stats=None, after_stats=None,
            project=None, processing_step=None, figures_dir=None):
    left, right = read_analysis(before, before_id), read_analysis(after, after_id)
    mode = left['context']['mode']
    if mode != right['context']['mode']: raise ArgumentError('SE и PE сравниваются отдельно')
    if before_id == after_id: raise ArgumentError('Нужны два разных ID наборов')
    bs, ats = read_stats(before_stats, before_id, mode), read_stats(after_stats, after_id, mode)
    for analysis,stats in ((left,bs),(right,ats)):
        if stats:
            for side in stats['qc_scope']:
                basic=analysis['extensions']['ngsme.legacy']['reads'].get(side,{}).get('metrics',{}).get('basic')
                if basic and basic['total_sequences']!=stats['files'][side]['reads']:
                    raise ArgumentError('Количество FastQC не соответствует статистике выбранного набора: '+side)
    relation = relationship(project, processing_step, before_id, after_id)
    if relation['kind'] == 'before_after':
        from ngsme_history import History
        state = History(project).read()[0]
        for analysis, stats, stats_path, dsid in ((left,bs,before_stats,before_id),(right,ats,after_stats,after_id)):
            if not any(e['payload'].get('result') == analysis and e['payload']['status']=='succeeded' for e in state.finished.values()):
                raise ArgumentError('Анализ не зарегистрирован как успешный результат в этой истории')
            if stats:
                if not any(a['sha256']==digest(stats_path) for a in state.artifacts.values()):
                    raise ArgumentError('Точный подсчёт не зарегистрирован в истории')
                roles={r['role']:state.artifacts[r['artifact_id']] for r in state.datasets[dsid]['payload']['artifact_roles']}
                for role,f in stats['files'].items():
                    if roles.get('other' if role=='singletons' else role,{}).get('sha256') != f['sha256']:
                        raise ArgumentError('Подсчёт относится к другим файлам набора')
    artifacts = [descriptor(p, kind, project) for p, kind in ((before, 'analysis.input'), (after, 'analysis.input'),
                 (before_stats, 'counts.input'), (after_stats, 'counts.input')) if p]
    result = {'schema_version': '1.0.0', 'result_type': 'qc.comparison', 'language': 'ru',
              'title': 'Сравнение качества — ' + before_id + ' → ' + after_id,
              'summary': '', 'completeness': 'complete' if bs and ats else 'partial',
              'context': {'sample_id': left['context']['sample_id'], 'before_dataset_id': before_id,
                          'after_dataset_id': after_id, 'mode': mode},
              'provenance': {'analyzer_version': __version__, 'ruleset_version': 'comparison.1.0.0',
                             'templates_version': 'comparison.1.0.0', 'input_artifact_ids': [a['artifact_id'] for a in artifacts],
                             'config_artifact_id': None, 'config_sha256': None, 'resolved_config': {},
                             'extensions': {'ngsme.build': __build__}},
              'module_assessments': [], 'metrics': [], 'findings': [], 'preprocessing_plan': None,
              'educational_experiments': [], 'narrative_blocks': [], 'figures': [], 'sources': [],
              'limitations': ['Рост качества оставшихся чтений не означает исправление ошибок и не доказывает улучшение сборки/картирования.',
                             'Позиционные графики описывают разные выборки; после обрезки координаты и состав прочтений меняются. Молекулы не сопоставляются.',
                             'Из средних качеств и квартилей не вычисляется доля оснований Q30; кривые адаптеров не суммируются.'],
              'extensions': {'ngsme.artifacts': artifacts, 'ngsme.comparison': {'schema_version': '1.0.0',
                  'relationship': relation, 'metrics': [], 'tables': {}, 'goals': []}}}
    block = result['extensions']['ngsme.comparison']
    def add(name, b, a, unit, scope, method, sources, note='', assessment='info', comparable=True):
        missing = b is None or a is None
        state = 'unavailable' if missing else 'comparable' if comparable else 'caution'
        block['metrics'].append({'name': name, 'before': b, 'after': a, 'unit': unit, 'scope': scope,
          'source': sources, 'method': method, 'comparability': state, 'missing_reason': 'Метрика отсутствует либо знаменатель равен нулю' if missing else None,
          'delta': a-b if type(a) in (int,float) and type(b) in (int,float) else None,
          'delta_unit': 'percentage_points' if unit == '%' else unit,
          'assessment': assessment if not missing else 'info', 'interpretation': note or ('Недостаточно данных' if missing else 'Измеренное изменение; не оценка оптимальности')})
    def value(stats, role, field):
        return stats['files'].get(role, {}).get(field) if stats else None
    roles = ['SE'] if mode == 'se' else ['R1', 'R2']
    for role in roles + (['unpaired_R1', 'unpaired_R2', 'singletons'] if mode == 'pe' else []):
        for field, unit in (('reads','reads'),('bases','nt')):
            add(field, value(bs,role,field), value(ats,role,field), unit, role, 'exact FASTQ count when supplied', [str(before_stats),str(after_stats)],
                'Отсутствующий файл/сведения не подменяются нулём; singletons не разделены по стороне' if role == 'singletons' else '')
    for field, unit in (('total_reads','reads'), ('total_bases','nt')):
        add(field, bs.get(field) if bs else None, ats.get(field) if ats else None, unit, 'all_outputs', 'sum exact file counts', [str(before_stats),str(after_stats)])
    def percent(num, den): return 100*num/den if num is not None and den and den > 0 else None
    if mode == 'pe':
        p0 = bs['pairs'] if bs and bs['pairs_verified'] else None
        p = ats['pairs'] if ats and ats['pairs_verified'] else None
        add('Сохранность пар', 100 if p0 else None, percent(p,p0), '%', 'pairs', '100*P/P0; ordered ID evidence', [str(before_stats),str(after_stats)])
    for field, name, scope in (('total_reads','Сохранность прочтений','all_outputs'), ('total_bases','Сохранность оснований','all_outputs')):
        b = bs[field] if bs else None; a = ats[field] if ats else None
        add(name, 100 if b else None, percent(a,b), '%', scope, '100*after/before; exact counts incl. singletons', [str(before_stats),str(after_stats)])
    if bs and ats and mode == 'pe':
        before_bases = sum(bs['files'][r]['bases'] for r in roles)
        after_bases = sum(ats['files'][r]['bases'] for r in roles)
        add('Сохранность оснований paired-набора',100 if before_bases else None,percent(after_bases,before_bases),'%','paired_only','100*paired_after/paired_before',[str(before_stats),str(after_stats)])
    old, new = left['extensions']['ngsme.legacy'], right['extensions']['ngsme.legacy']
    same_settings = (left['provenance']['extensions'].get('ngsme.fastqc_versions') == right['provenance']['extensions'].get('ngsme.fastqc_versions') and
                     left['context']['metadata'].get('fastqc_settings') == right['context']['metadata'].get('fastqc_settings'))
    if not same_settings: result['limitations'].append('Версии/настройки FastQC различаются: табличные показатели требуют осторожного сопоставления.')
    for side in roles:
        a, b = old['reads'].get(side), new['reads'].get(side)
        if not a or not b: result['completeness'] = 'partial'; continue
        for key in ('length','quality','sequence_quality','adapter','n_content','gc','base_content','duplication','overrepresented','tile','kmer'):
            pre, post = a['metrics'].get(key), b['metrics'].get(key)
            block['tables'][side+'.'+key] = {'before': pre, 'after': post, 'source': [str(before),str(after)],
                'method': 'FastQC reported bins preserved; no interpolation', 'comparability': 'caution' if pre and post else 'unavailable'}
            if not pre or not post: result['completeness'] = 'partial'
            if key in ('quality','adapter','n_content','length','sequence_quality') and pre and post and figures_dir:
                t1, xu, yu = series(key, pre); t2, _, _ = series(key, post)
                traces = {'before '+n:v for n,v in t1.items()}; traces.update({'after '+n:v for n,v in t2.items()})
                svg = svg_plot(side+' '+key+'; separate populations, original bins', traces, xu, yu)
                if svg:
                    path = Path(figures_dir)/(side+'-'+key+'.svg'); atomic_write(path, svg)
                    item = descriptor(path, 'comparison.figure', project); artifacts.append(item)
                    result['figures'].append({'figure_id': stable(before_id,after_id,side,key), 'status':'available',
                        'artifact_id':item['artifact_id'], 'title':side+' '+key, 'caption':'Исходные бины двух выборок; интерполяция не выполнялась.',
                        'alt_text':side+' '+key+' до/после', 'module_key': key, 'read':side, 'axes':{'x':xu,'y':yu}, 'origin':'redrawn', 'evidence':[], 'finding_ids':[],
                        'limitations':['Координаты относятся к разным выборкам; не к тем же молекулам.']})
        for key, field, label in (('adapter','max_single_adapter_percent','Адаптерный сигнал (max одной кривой)'), ('n_content','maximum_percent','N (максимум по позициям)')):
            av = a['derived_metrics'].get(key,{}).get(field); bv = b['derived_metrics'].get(key,{}).get(field)
            add(label,av,bv,'%',side,'maximum reported/derived single curve; not summed',[str(before),str(after)],
                'Разные выборки и бины; уменьшение сигнала не доказывает устранения всех загрязнений', 'info',same_settings)
        for field,label in (('position_weighted_mean_q','Среднее Q по позициям'), ('minimum_median_q','Минимальная медиана Q'),
                            ('positions_median_at_least_q30_percent','Позиции с медианой Q≥30')):
            add(label,a['derived_metrics'].get('quality',{}).get(field),b['derived_metrics'].get('quality',{}).get(field),
                '%' if field.endswith('percent') else 'Phred',side,'FastQC aggregate positions; bin-width weighted; not base Q30 fraction',
                [str(before),str(after)],'Агрегат позиций, не доля оснований Q30 и не сопоставление одних молекул',comparable=same_settings)
        for action in left['preprocessing_plan']['actions']:
            if side not in action['target_reads'] or action['type'] not in ('QUALITY_TRIMMING','ADAPTER_TRIMMING','N_FILTERING') or action['disposition']=='not_indicated':
                continue
            post=next((x for x in right['preprocessing_plan']['actions'] if x['type']==action['type'] and side in x['target_reads']),None)
            available=b['metrics'].get({'QUALITY_TRIMMING':'quality','ADAPTER_TRIMMING':'adapter','N_FILTERING':'n_content'}[action['type']])
            outcome='unavailable' if not available else 'signal_persists' if post and post['disposition'] not in ('not_indicated',) else 'signal_not_detected'
            explanation={'unavailable':'Недостаточно данных для проверки цели.',
                         'signal_persists':'Диагностический сигнал сохраняется; автоматического повторного тримминга нет.',
                         'signal_not_detected':'В оставшейся выборке прежнее показание не обнаружено; это не доказательство оптимальности.'}[outcome]
            block['goals'].append({'operation':action['type'],'read':side,'outcome':outcome,'explanation':explanation})
        for ma in left['module_assessments']:
            if ma['read'] != side: continue
            mb=next((x for x in right['module_assessments'] if x['read']==side and x['module_key']==ma['module_key']),None)
            if mb and ma['summary'] != mb['summary']:
                result['narrative_blocks'].append({'block_id':stable(side,ma['module_key']), 'kind':'observations','order':len(result['narrative_blocks']),
                    'title':side+' '+ma['name'], 'text':'До: '+ma['summary']+' После: '+mb['summary'], 'finding_ids':[], 'figure_ids':[], 'source_ids':[]})
    if figures_dir and bs and ats:
        for field, unit in (('total_reads','reads incl. singletons'),('total_bases','nt incl. singletons')):
            path=Path(figures_dir)/(field+'.svg')
            atomic_write(path,svg_plot(field,{'before':[(0,0,bs[field])], 'after':[(1,1,ats[field])]},'0=before; 1=after',unit))
            item=descriptor(path,'comparison.figure',project); artifacts.append(item)
            result['figures'].append({'figure_id':stable(before_id,after_id,field),'status':'available','artifact_id':item['artifact_id'],
                'title':field,'caption':'Точные количества; все сохранённые выходы.','alt_text':field, 'module_key':field, 'read':'sample', 'axes':{'x':'0=before; 1=after','y':unit}, 'origin':'redrawn', 'evidence':[], 'finding_ids':[], 'limitations':[]})
    retained = next(m for m in block['metrics'] if m['name']=='Сохранность прочтений')['after']
    result['summary'] = ('Сохранено прочтений: '+f'{retained:.2f}%.' if retained is not None else 'Сохранность прочтений недоступна: нет точных подсчётов или исходный набор пуст.')
    result['summary'] += ' После анализа: '+right['preprocessing_plan']['decision']+'. Остаточные проблемы отражены в оценках модулей; повторный тримминг автоматически не назначается.'
    result['summary'] += ' Достижение downstream-цели не проверено.'
    return result


def save_comparison(result, output):
    path=Path(output)
    validate_result(result)
    atomic_write(path, json_text(result))
    atomic_write(path.with_suffix('.summary.txt'), render(result,'summary'))
    atomic_write(path.with_suffix('.txt'), render(result,'full'))
