"""Reads-preparation v1 data/decision bridge. External tools remain in Bash.

This is a fixed route, not a command/workflow interpreter. Plans never contain
executable shell text. All events use the existing History writer.
"""
import argparse
import copy
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import sys

from . import bridge
from .io import atomic, encoded, read_json, digest
from .writer import History, artifact, uid, now
from .validation import HistoryError, require, validate_result
from fastqc_analyzer.config import validate_metadata, load_config
from fastqc_analyzer.statistics import count_dataset
from fastqc_analyzer.variants import TRIMMERS

ROUTE = 'reads_preparation.v1'
OPS = ('QUALITY_TRIMMING','ADAPTER_TRIMMING','LENGTH_FILTERING')


def write(path, value): atomic(Path(path), encoded(value, True))


def prepare(config, project, root, tools, output):
    config, project, root = Path(config).resolve(), Path(project).resolve(), Path(root).resolve()
    require(project.parent == root/'projects' and not (root/'projects').is_symlink(), 'Проект вне корня установки')
    value = read_json(config)
    allowed = {'schema_version','source','mode','roles','accession','trimmer','metadata','config','education_policy',
               'education_profiles','max_experiments','resources','parameter_mode','parameters','allowed_operations','profile'}
    require(value.keys() <= allowed and value.get('schema_version') == '1.0.0', 'Неизвестные настройки/версия конфигурации цикла')
    mode, source, tool = value.get('mode'), value.get('source','fastq'), value.get('trimmer','trimmomatic')
    require(mode in ('se','pe') and source in ('fastq','sra') and tool in TRIMMERS, 'Неверный режим, источник или инструмент')
    roles = value.get('roles', {})
    if source == 'fastq':
        require(set(roles) == ({'SE'} if mode=='se' else {'R1','R2'}), 'Нужно явно задать роли одного SE-файла или одной пары')
        roles = {k:str((config.parent / p).resolve()) for k,p in roles.items()}
        require(len(set(roles.values())) == len(roles), 'Один файл занимает две роли')
        require(all(Path(p).is_file() and os.access(p,os.R_OK) and not any(ord(c)<32 for c in p) for p in roles.values()), 'Входные файлы недоступны')
    else:
        require(not roles and re.fullmatch(r'(SRR|ERR|DRR)[0-9]{1,29}',value.get('accession','')), 'Для SRA нужен один Run ID')
    md = value.get('metadata', {})
    if isinstance(md,str):
        md_path = config.parent/md; md=read_json(md_path); md_base=md_path.resolve().parent
    else: md_base=config.parent
    md = validate_metadata(md)
    require('dataset_id' not in md, 'Полный цикл сам создаёт ID наборов; уберите metadata.dataset_id, sample_id можно задать явно')
    require(not md.get('mode') or md['mode']==mode, 'Режим противоречит metadata.mode')
    md['mode']=mode
    if md.get('adapter_fasta'):
        adapters = (md_base / md['adapter_fasta']).resolve()
        require(adapters.is_file() and 0 < adapters.stat().st_size <= 1024 * 1024, 'Нужен FASTA адаптеров размером до 1 МиБ')
        checksum = digest(adapters)
        require(md.get('adapter_sha256', checksum) == checksum, 'SHA-256 FASTA адаптеров не совпадает с указанным')
        md.update(adapter_fasta=str(adapters), adapter_sha256=checksum)
    rules = load_config(config.parent/value['config']) if value.get('config') else load_config()
    education = value.get('education_policy','suggest_only')
    require(education in ('off','suggest_only','run_selected'), 'Неизвестная учебная политика')
    profiles = value.get('education_profiles',[])
    maximum = value.get('max_experiments',1)
    require(type(maximum) is int and 0<=maximum<=1 and isinstance(profiles,list) and len(profiles)<=1 and set(profiles)<= {'quality_q20'}, 'В v1 доступен один ограниченный учебный профиль quality_q20')
    require(education != 'run_selected' or profiles and maximum==1, 'Для run_selected заранее выберите quality_q20 и лимит 1')
    resources = {'threads':2,'memory_mb':1024,'minimum_free_bytes':100*1024*1024}
    require(set(value.get('resources',{}))<=resources.keys(),'Неизвестное ограничение ресурсов')
    resources.update(value.get('resources',{}))
    require(all(type(x) is int for x in resources.values()) and 1<=resources['threads']<=8 and 256<=resources['memory_mb']<=8192 and resources['minimum_free_bytes']>=0,'Недопустимые ресурсы')
    estimate = max(resources['minimum_free_bytes'],sum(Path(p).stat().st_size for p in roles.values())*8)
    require(shutil.disk_usage(project).free >= estimate,'Недостаточно свободного места для оценки размера результатов')
    policy = value.get('parameter_mode','auto')
    params = value.get('parameters',{})
    require(policy in ('auto','manual') and set(params)<= {'quality_threshold','minimum_length','window_size','operations'},'Неизвестная политика параметров')
    operations = value.get('allowed_operations',list(OPS))
    require(isinstance(operations,list) and set(operations)<=set(OPS),'Неизвестные разрешённые операции')
    if policy=='manual':
        require(isinstance(params.get('operations'),list) and params['operations'] and set(params['operations'])<=set(operations),'Ручной план должен явно задавать операции')
        require(type(params.get('quality_threshold',20)) is int and 1<=params.get('quality_threshold',20)<= (30 if tool=='fastp' else 40),'Недопустимый Q')
    for key, lo, hi in (('minimum_length',1,1000000),('window_size',1,1000)):
        if key in params: require(type(params[key]) is int and lo<=params[key]<=hi,'Некорректный '+key)
    if params.get('minimum_length'): md['minimum_length']=params['minimum_length']
    require('minimum_length' not in md or md['minimum_length']==params.get('minimum_length'), 'Минимальную длину полного цикла задавайте в parameters.minimum_length')
    require(not params.get('minimum_length') or 'LENGTH_FILTERING' in operations, 'MINLEN требует разрешения LENGTH_FILTERING')
    versions = read_json(tools)
    require({'fastqc',tool} <= versions.keys() and all(v.get('version') and Path(v['executable']).is_file() for v in versions.values()),'Инструменты не проверены')
    if source=='sra': require('sra-tools' in versions,'SRA Toolkit не проверен')
    version_numbers=re.findall(r'\d+\.\d+(?:\.\d+)?', versions[tool]['version'])
    md['trimmer_version']=version_numbers[-1] if tool=='bbduk' else version_numbers[0] if version_numbers else versions[tool]['version']
    plan={'schema_version':'1.0.0','route_version':ROUTE,'plan_id':uid(),'ngsme_version':'0.4.6',
          'project':str(project),'input':{'source':source,'accession':value.get('accession'),'dataset_id':uid(),'mode':mode,'roles':roles},
          'tools':versions,'trimmer':tool,'metadata':md,'rules':rules,'profile':value.get('profile','conservative'),
          'parameter_mode':policy,'parameters':params,'allowed_operations':operations,
          'education':{'policy':education,'profiles':profiles,'max_experiments':maximum},'resources':resources,
          'conditional_stages':['acquire_if_sra','count','qc','interpret','resolve','trim_if_ready','count_after','qc_after','interpret_after','compare','education_if_selected'],
          'readiness':{'free_bytes':shutil.disk_usage(project).free,'estimated_required_bytes':estimate,'estimate_is_guarantee':False,
                       'memory_policy':'memory_mb limits JVM heap in child processes; not a hard RSS limit for native tools or the OS'},
          'config_source':str(config),'config_sha256':digest(config)}
    require(plan['profile']=='conservative','Неподдержанный профиль автоматических решений')
    validate_plan(plan)
    write(output,plan)
    return plan


def validate_plan(plan):
    from .validation import validate
    validate(plan,'run-plan')
    require(plan['route_version']==ROUTE,'Маршрут больше не поддерживается; создайте новый план')


def initialize(c,h,plan,folder=None):
    validate_plan(plan)
    folder=folder or h.root/'runs'/c['run_id']
    folder.mkdir(parents=True,exist_ok=True)
    if plan['metadata'].get('adapter_fasta'):
        # QC, trimming and history all refer to the same frozen input for every lane.
        from fastqc_analyzer.explain import descriptor
        md = dict(plan['metadata'])
        src = Path(md['adapter_fasta'])
        target = h.root / 'runs' / c['run_id'] / 'inputs' / 'adapters.fasta'
        if not target.exists():
            with src.open('rb') as stream:
                data = stream.read(1024 * 1024 + 1)
            require(0 < len(data) <= 1024 * 1024, 'Некорректный размер FASTA адаптеров')
            checksum = hashlib.sha256(data).hexdigest()
            require(md.get('adapter_sha256', checksum) == checksum, 'FASTA адаптеров изменился после подготовки плана')
            atomic(target, data)
        a = descriptor(target, 'adapters.fasta', h.root, md.get('adapter_artifact_id'))
        require(md.get('adapter_sha256', a['sha256']) == a['sha256'], 'Повреждена копия FASTA адаптеров')
        existing = h.read()[0].artifacts.get(a['artifact_id'])
        if existing:
            require(existing['kind'] == a['kind'] and existing['sha256'] == a['sha256'], 'Конфликт ID FASTA адаптеров')
        else:
            bridge.register(h, c, a)
        md.update(adapter_fasta=str(target), adapter_artifact_id=a['artifact_id'], adapter_sha256=a['sha256'])
        plan = dict(plan, metadata=md)
    write(folder/'run_plan.json',plan)
    bridge.register(h,c,artifact(h.root,folder/'run_plan.json',kind='run.plan'))
    for name,value in (('metadata',plan['metadata']),('rules',plan['rules'])): write(folder/(name+'.json'),value)
    c.update(cycle=True,plan=str(folder/'run_plan.json'),run_directory=str(folder),run_status='partial',
             cycle_dependencies=[],final_dataset_id=None,selected_artifact_ids=[],main_result_id=None)


def current(path):
    c,h=bridge.context(path)
    if not c.get('run_directory'):
        c['run_directory']=str(h.root/'runs'/c['run_id']); c['cycle_dependencies']=[]; bridge.save(path,c)
    return c,h,read_json(c['plan']) if c.get('plan') else {}


def start_step(path,key,inputs=(),datasets=(),execution=None):
    c,h,plan=current(path)
    sid=uid(); directory=Path(c['run_directory'])/c['branch_id']/sid
    directory.mkdir(parents=True)
    aids=[]
    existing = list(h.read()[0].artifacts.values()) if inputs else []
    for p in inputs:
        item = artifact(h.root,p)
        match = next((a for a in reversed(existing) if a['producer_step_id'] and a['location']==item['location']
                      and a['sha256']==item['sha256']),None)
        aid = match['artifact_id'] if match else bridge.register(h,c,item)
        if aid not in aids: aids.append(aid)
    bridge.emit(h,c,'step.started',{'step_key':key,'sample_id':c['sample_id'],'input_artifact_ids':aids,
        'input_dataset_ids':list(datasets),'depends_on_step_ids':c.get('cycle_dependencies',[]),'retry_of':None,'planned_execution':execution},sid)
    c['cycle_active']={'step_id':sid,'directory':str(directory),'started_at':now(),'key':key}
    bridge.save(path,c)
    return sid,directory


def finish_step(path,status,reason,files=(),result=None,error=None,*,extensions=None,execution=None,seconds=None):
    c,h,plan=current(path); active=c['cycle_active']; sid=active['step_id']
    arts=[artifact(h.root,p,producer=sid,kind='analysis.json' if result and Path(p).suffix=='.json' and read_json(p)==result else 'cycle.output') for p in files]
    if result:
        state=h.read()[0]
        for a in result['extensions']['ngsme.artifacts']:
            if a['artifact_id'] not in state.artifacts:
                new=copy.deepcopy(a)
                if a['artifact_id'] in result['provenance']['input_artifact_ids']:
                    bridge.register(h,c,new)
                else: new['producer_step_id']=sid; arts.append(new)
    if execution:
        execution['log_artifact_ids']=[a['artifact_id'] for a in arts if a['location'].get('path','').endswith('/execution.log')]
    event=bridge.emit(h,c,'step.finished',{'status':status,'reason':reason,'execution':execution,'duration_seconds':seconds,
        'output_artifacts':arts,'result':result,'error':error,'extensions':extensions or {}},sid)
    c['cycle_active']=None
    if status=='succeeded': c['cycle_dependencies']=[sid]
    bridge.save(path,c)
    return event


def make_manifest(path, output, *, input_manifest=None, directory=None, source=False):
    c,h,plan=current(path)
    mode=plan['input']['mode']
    if source:
        roles=plan['input']['roles']
        if plan['input']['source']=='sra':
            accession=plan['input']['accession']; base=h.root/'FastQ'
            roles={'SE':str(base/(accession+'.fastq'))} if mode=='se' else {'R1':str(base/(accession+'_1.fastq')),'R2':str(base/(accession+'_2.fastq'))}
            # Split-3 singleton provenance is unknown; keep it as a separate role.
            if mode=='pe' and (base/(accession+'.fastq')).is_file(): roles['singletons']=str(base/(accession+'.fastq'))
        dataset_id=plan['input']['dataset_id']; parent=[]
    else:
        files=sorted(Path(directory).glob('*.fastq.gz'))
        roles={}
        for f in files:
            role='SE' if mode=='se' else ('unpaired_R1' if '_unpaired1.' in f.name else 'unpaired_R2' if '_unpaired2.' in f.name else
                    'singletons' if '_singletons.' in f.name else 'R1' if '_R1.' in f.name else 'R2' if '_R2.' in f.name else None)
            require(role is not None and role not in roles,'Неоднозначный набор результатов')
            roles[role]=str(f.resolve())
        require(len(files)==len(roles) and ({'SE'} if mode=='se' else {'R1','R2'})<=roles.keys(),'Выходной набор неполон')
        dataset_id=uid(); parent=[read_json(input_manifest)['dataset_id']]
    manifest={'schema_version':'1.0.0','dataset_id':dataset_id,'mode':mode,'roles':roles,
              'parent_dataset_ids':parent,'producer_step_ids':[c['last_tool_step']] if not source else [],
              'data_state':plan['metadata'].get('data_state','unspecified') if source else 'processed'}
    write(output,manifest)
    return manifest


def count(path, manifest_path, output):
    manifest=read_json(manifest_path)
    sid,folder=start_step(path,'reads.validate_count',[manifest_path,*manifest['roles'].values()])
    try:
        stats=count_dataset(manifest_path); write(output,stats)
        finish_step(path,'succeeded','FASTQ structure and exact counts; ordered mate IDs checked.',[output])
        c,h,plan=current(path)
        ids=[]
        for role,p in manifest['roles'].items():
            item=artifact(h.root,p,kind='reads',hash_file=False)
            item['sha256']=stats['files'][role]['sha256']; item['extensions']={}
            ids.append({'artifact_id':bridge.register(h,c,item),'role':'other' if role=='singletons' else role})
        bridge.emit(h,c,'dataset.registered',{'dataset_id':manifest['dataset_id'],'sample_id':c['sample_id'],'kind':'reads',
            'parent_dataset_ids':manifest.get('parent_dataset_ids',[]),'artifact_roles':ids,
            'context':{'mode':manifest['mode'],'stats_path':str(output),'pairs_verified':stats['pairs_verified'],
                       'producer_step_ids':manifest.get('producer_step_ids',[]),'data_state':manifest['data_state']}})
        c['dataset_id']=manifest['dataset_id']; c['current_manifest']=str(manifest_path); c['current_stats']=str(output)
        if not manifest['parent_dataset_ids']:
            c.update(baseline_manifest=str(manifest_path),baseline_stats=str(output),final_dataset_id=manifest['dataset_id'],selected_artifact_ids=[r['artifact_id'] for r in ids])
        bridge.save(path,c)
        return stats
    except Exception as error:
        c=bridge.context(path)[0]
        if c.get('cycle_active'): finish_step(path,'failed',str(error),error={'code':'INVALID_READS','message':str(error),'details':{}})
        raise


def verify_analysis(path, output):
    c,h=bridge.context(path); result=read_json(output); validate_result(result)
    require(result['result_type']=='fastqc.analysis' and result['context']['sample_id']==c['sample_id'] and
            result['context']['dataset_id']==c['dataset_id'] and result['extensions'].get('ngsme.attempt_id')==c['analysis_step_id'],'Результат не соответствует текущему набору/попытке')
    require(set(result['provenance']['input_artifact_ids'])==set(c['analysis_input_ids'].values()),'Результат относится к другим отчётам')
    if c.get('cycle'):
        require(result['provenance']['resolved_config']==read_json(c['plan'])['rules'],'Результат относится к другой конфигурации правил')
        stats=read_json(c['current_stats'])
        for role in stats['qc_scope']:
            basic=result['extensions']['ngsme.legacy']['reads'].get(role,{}).get('metrics',{}).get('basic')
            if basic:
                require(basic['total_sequences']==stats['files'][role]['reads'] and
                        basic['filename']==Path(stats['files'][role]['path']).name,
                        'FastQC не соответствует файлу и количеству текущего набора: '+role)
    state=h.read()[0]
    for a in result['extensions']['ngsme.artifacts']:
        if a['artifact_id'] in c['analysis_input_ids'].values(): require(a['sha256']==state.artifacts[a['artifact_id']]['sha256'],'Исходный ZIP изменился')
    for name in ('analysis.txt','analysis.summary.txt'):
        target=Path(output).parent/name
        require(target.is_file() and target.stat().st_size,'Обязательное представление отсутствует')
        from .validation import clean
        clean(target.read_text('utf-8'))
    return result


def decide(path, output):
    c,h,plan=current(path); state=h.read()[0]; result=state.events[c['analysis_event_id']]['payload']['result']
    p=result['preprocessing_plan']; legacy=result['extensions']['ngsme.legacy']
    blocked=[]; operations=[]; params=plan['parameters']; manual=plan['parameter_mode']=='manual'
    if legacy['analysis_context'].get('specialised_library'):
        blocked.append('Для этой специализированной библиотеки нужен отдельный проверенный профиль обработки.')
    if p['pipeline_readiness']=='blocked' or p['decision']=='INSUFFICIENT_DATA' or not legacy['analysis_context']['all_core_data_available']:
        blocked.append('Анализ неполон или неприменим для автоматической обработки.')
    if manual: operations=list(params['operations'])
    elif p['decision'] in ('NOT_INDICATED','CONSIDER'): operations=[]
    else:
        required_types={r['type'] for r in legacy['recommendations'] if r['strength']=='RECOMMENDED'}
        for action in p['actions']:
            if action['disposition']=='recommended' and action['type'] in OPS: operations.append(action['type'])
            if action['disposition']=='blocked' and action['type'] in required_types:
                blocked.extend(action['blockers'] or ['Недоступны данные '+action['type']])
    for operation in operations:
        action=next((a for a in p['actions'] if a['type']==operation),None)
        if operation not in plan['allowed_operations']: blocked.append('Операция не разрешена: '+operation)
        if not manual and (not action or not action['execution_ready']): blocked.append('Не готова операция: '+operation)
    tool=plan['trimmer']; adapter_policy='off'; fasta=plan['metadata'].get('adapter_fasta','')
    if operations and params.get('minimum_length') and 'LENGTH_FILTERING' not in operations:
        operations.append('LENGTH_FILTERING')
    if 'ADAPTER_TRIMMING' in operations:
        if fasta:
            require(Path(fasta).is_file(),'FASTA адаптеров недоступен')
            adapter_policy='provided'
        elif tool in ('fastp','trim-galore'): adapter_policy='auto'
        else: blocked.append('Неизвестны подтверждённые адаптеры для '+tool)
        if tool=='sickle-trim': blocked.append('Sickle не удаляет адаптеры')
    if tool=='trim-galore' and operations and adapter_policy=='off': blocked.append('Trim Galore здесь не поддерживает обработку только качества')
    if 'LENGTH_FILTERING' in operations and 'minimum_length' not in params: blocked.append('Не задан пользовательский MINLEN')
    quality=params.get('quality_threshold',plan['rules']['variants']['tail_quality'])
    window=params.get('window_size',plan['rules']['variants']['window_size'])
    minimum=params.get('minimum_length',0)
    candidate=None
    if c.get('genome') and operations and not manual:
        variant=legacy['variant_plan']
        if variant['status']!='ready':
            blocked.extend(variant['blocked_reasons'])
        else:
            require(len(variant['variants'])==1 and variant['variants'][0]['role']=='candidate','Ожидался один основной вариант Analyzer')
            candidate=variant['variants'][0]
            values=candidate['parameters']
            quality=values['quality_threshold']; window=values['window_size']
            minimum=params.get('minimum_length',values['minimum_length'])
            if minimum and 'LENGTH_FILTERING' not in operations: operations.append('LENGTH_FILTERING')
    if tool=='fastp' and quality>30: blocked.append('fastp поддерживает Q до 30')
    resolution={'schema_version':'1.0.0','status':'blocked' if blocked else 'run' if operations else 'skip',
        'operations':operations,'tool':tool,'quality':quality,'minimum_length':minimum,
        'window':window,'adapter_policy':adapter_policy,'adapter_fasta':fasta,
        'reasons':blocked or [p['rationale'] if not manual else 'Пользователь заранее выбрал ручной план; это не рекомендация анализатора.'],
        'source_analysis_event':c['analysis_event_id'],'baseline_dataset_id':c['dataset_id'],'parameter_origin':'user' if manual else 'rule policy; not an optimum'}
    if candidate:
        resolution['candidate_id']=candidate['id']
    if not manual:
        resolution['reasons'] += [a['type']+': сопутствующее действие не исполнено ('+a['disposition']+'); '+a['rationale']
                                 for a in p['actions'] if a['type'] not in operations and a['disposition'] in ('consider','blocked')]
    write(output,resolution)
    bridge.register(h,c,artifact(h.root,output,kind='processing.resolution'))
    bridge.emit(h,c,'decision.recorded',{'decision_id':uid(),'proposal_id':p['proposal_id'],'proposal_event_id':c['analysis_event_id'],
       'selected_by':'user' if manual else 'policy','policy_id':None if manual else 'reads_preparation.conservative.v1',
       'reason':'; '.join(resolution['reasons']),'finding_ids':[]})
    c.update(baseline_analysis=c['analysis_output'],baseline_analysis_event=c['analysis_event_id'],
             baseline_analysis_step=c['analysis_step_id'],cycle_dependencies=[c['analysis_step_id']],resolution=str(output))
    bridge.save(path,c)
    if resolution['status']!='run':
        for key in ('reads.trim','qc.fastqc.after','qc.interpret.after','qc.compare'):
            start_step(path,key,datasets=[c['dataset_id']])
            finish_step(path,'skipped','; '.join(resolution['reasons']))
        c=bridge.context(path)[0]; c['run_status']='partial' if blocked else 'succeeded'; bridge.save(path,c)
    return resolution


def compare_saved(path,before,after,before_stats,after_stats,output,processing_step):
    c,h,plan=current(path)
    left,right=read_json(before),read_json(after)
    start_step(path,'qc.compare',[p for p in (before,after,before_stats,after_stats) if p],[right['context']['dataset_id']] if c.get('cycle') else [])
    try:
        from fastqc_analyzer.comparison import compare,save_comparison
        result=compare(before,after,left['context']['dataset_id'],right['context']['dataset_id'],before_stats=before_stats,after_stats=after_stats,
                       project=h.root,processing_step=processing_step,figures_dir=Path(output).parent/'figures')
        save_comparison(result,output)
        finish_step(path,'succeeded','Сравнение измеренных результатов; полнота и ограничения внутри результата.',
                    [output,Path(output).with_suffix('.summary.txt'),Path(output).with_suffix('.txt')],result)
        c=bridge.context(path)[0]
        if c.get('cycle') and c['branch_id']==c['main_branch_id']:
            complete=(right['preprocessing_plan']['decision']!='INSUFFICIENT_DATA' and
                      right['preprocessing_plan']['pipeline_readiness']!='blocked' and
                      right['extensions']['ngsme.legacy']['analysis_context']['all_core_data_available'])
            c['run_status']='succeeded' if complete else 'partial'
            if complete:
                c['final_dataset_id']=right['context']['dataset_id']
                state=h.read()[0]; c['selected_artifact_ids']=[r['artifact_id'] for r in state.datasets[c['final_dataset_id']]['payload']['artifact_roles']]
        bridge.save(path,c)
        return result
    except Exception as error:
        if bridge.context(path)[0].get('cycle_active'): finish_step(path,'failed',str(error),error={'code':'COMPARISON','message':str(error),'details':{}})
        raise


def education(path,output):
    c,h,plan=current(path)
    result=h.read()[0].events[c['baseline_analysis_event']]['payload']['result']
    candidates=result['educational_experiments']
    allowed=(plan['education']['policy']=='run_selected' and 'quality_q20' in plan['education']['profiles'] and
             candidates and candidates[0]['execution_ready'] and plan['trimmer']!='trim-galore')
    choice={'status':'run' if allowed else 'skip','reason':'Выбран отдельный опыт quality_q20.' if allowed else 'Применимый разрешённый опыт не выбран или его параметры не готовы.'}
    if allowed:
        proposal=candidates[0]
        c['branch_id']=c['main_branch_id']; c['dataset_id']=plan['input']['dataset_id']
        bridge.emit(h,c,'decision.recorded',{'decision_id':uid(),'proposal_id':proposal['proposal_id'],'proposal_event_id':c['baseline_analysis_event'],
            'selected_by':'policy','policy_id':'education.quality_q20.v1','reason':choice['reason'],'finding_ids':[]})
        branch=uid()
        bridge.emit(h,c,'branch.created',{'name':'quality_q20','kind':'educational','parent_branch_id':c['main_branch_id'],
            'baseline_dataset_id':c['dataset_id'],'proposal_id':proposal['proposal_id'],'hypothesis':proposal['hypothesis']},branch=branch)
        c['branch_id']=branch; c['cycle_dependencies']=[c['baseline_analysis_step']]
        choice.update(tool=plan['trimmer'],quality=20,minimum_length=0,window=4,adapter_policy='off',adapter_fasta='',operations=['QUALITY_TRIMMING'])
    write(output,choice); bridge.register(h,c,artifact(h.root,output,kind='education.resolution')); bridge.save(path,c)
    return choice


def abort(path,reason,cancelled=False):
    c,h,plan=current(path); state=h.read()[0]
    terminal_error=any(e['run_id']==c['run_id'] and e['payload']['status'] in ('failed','cancelled') for e in state.finished.values())
    if not cancelled and not terminal_error and not any(e['run_id']==c['run_id'] and s not in state.finished for s,e in state.steps.items()):
        start_step(path,'route.stop')
        finish_step(path,'failed',reason,error={'code':'CYCLE_STOP','message':reason,'details':{}})
        c,h,plan=current(path); state=h.read()[0]
    for sid,start in state.steps.items():
        if start['run_id']!=c['run_id'] or sid in state.finished: continue
        previous=c['branch_id']; c['branch_id']=start['branch_id']
        current_task=c.get('current_step') or {}; outputs=[]; execution=None
        if current_task.get('step_id')==sid:
            log=Path(current_task['directory'])/'execution.log'
            if log.is_file(): outputs=[artifact(h.root,log,producer=sid,kind='execution.log')]
            execution=current_task['execution']; execution.update(finished_at=now(),exit_code=130 if cancelled else 1,log_artifact_ids=[a['artifact_id'] for a in outputs])
        if start['payload']['step_key']=='reads.mapping_and_incremental_merge' and c.get('genome_root'):
            directory=Path(c['genome_root'])/'mapping'
            for name in ('resource-plan.pre-index.json','resource-plan.json'):
                report=directory/name
                if report.is_file() and not report.is_symlink() and not directory.is_symlink():
                    outputs.append(artifact(h.root,report,producer=sid,kind='cycle.output'))
        bridge.emit(h,c,'step.finished',{'status':'cancelled' if cancelled else 'failed','reason':reason,'execution':execution,'duration_seconds':None,
            'output_artifacts':outputs,'result':None,'error':None if cancelled else {'code':'CYCLE_STOP','message':reason,'details':{}},'extensions':{}},sid)
        c['branch_id']=previous
    c['run_status']='cancelled' if cancelled else 'partial'; c['cycle_active']=None; c['current_step']=None
    if c.get('genome') and not c.get('genome_results'):
        c['selected_artifact_ids']=[]
        # The outer Bash cleanup may also call abort after a failing worker.
        c.setdefault('genome_stop_reason', reason)
    bridge.save(path,c)


def main(argv=None):
    p=argparse.ArgumentParser()
    p.add_argument('command',choices=('prepare','verify-analysis','manifest','count','decide','compare','education','abort','get'))
    for name in ('context','config','project','root','tools','output','input','manifest','directory','before','after','before-stats','after-stats'):
        p.add_argument('--'+name,type=Path)
    p.add_argument('--source',action='store_true'); p.add_argument('--cancelled',action='store_true')
    p.add_argument('--reason',default='Цикл остановлен'); p.add_argument('--processing-step'); p.add_argument('--field')
    a=p.parse_args(argv)
    try:
        if a.command=='prepare': value=prepare(a.config,a.project,a.root,a.tools,a.output)
        elif a.command=='verify-analysis': verify_analysis(a.context,a.input); return 0
        elif a.command=='manifest': value=make_manifest(a.context,a.output,input_manifest=a.manifest,directory=a.directory,source=a.source)
        elif a.command=='count': value=count(a.context,a.manifest,a.output)
        elif a.command=='decide': value=decide(a.context,a.output)
        elif a.command=='compare': value=compare_saved(a.context,a.before,a.after,a.before_stats,a.after_stats,a.output,a.processing_step)
        elif a.command=='education': value=education(a.context,a.output)
        elif a.command=='abort': abort(a.context,a.reason,a.cancelled); return 0
        else:
            value=read_json(a.input) if a.input else bridge.context(a.context)[0]
            for key in a.field.split('.'): value=value[key]
            if isinstance(value,(list,dict)): print(json.dumps(value,ensure_ascii=False))
            else: print('' if value is None else value)
            return 0
        print(encoded(value).decode(),end=''); return 0
    except Exception as e:
        print('ОШИБКА ЦИКЛА: '+str(e),file=sys.stderr); return 3


if __name__=='__main__': raise SystemExit(main())
