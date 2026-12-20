"""Preflight for a single biological sample, from raw files to a joint call."""
import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

from fastqc_analyzer.variants import TRIMMERS
from . import calling, gem3_index, mapping, seqmap, mapme_adapter, mapme_groups, mapme_queue
from . import resource_manager as rm
from .caller_profiles import FIELDS
from .io import atomic, digest, encoded, read_json
from .mapping_selection import stem
from .quality_resources import candidates as known_sites_candidates
from .reference import inspect_reference
from .validation import HistoryError, require

ROUTE = 'reads_to_variants.v2'
# Keep callers of the full-cycle planner and old plan readers compatible.
MIB = rm.MIB
PROFILES = rm.PROFILES
cpu_limit = rm.cpu_limit
schedule = rm.schedule


def record_resource_failure(path, phase, error, proposal, *, status='blocked'):
    """Keep the last measurement, including when a proposal failed before scheduling."""
    evidence = getattr(error, 'evidence', {})
    report = dict(proposal)
    report.update({key: value for key, value in evidence.items() if value is not None})
    if status == 'blocked':
        # Disk space or a missing index can also block the run. Only the
        # memory decision itself can establish a RAM shortfall.
        report['memory_warning'] = None
    if 'phase' in evidence:
        report['resource_phase'] = evidence['phase']
    report.update(status=status, phase=phase, reason=str(error))
    atomic(path, encoded(report, True))


def raw_jobs(project, mode='auto'):
    require(mode in ('auto','pe','se'), 'Режим входов: auto, pe или se')
    folder = Path(project)/'FastQ'
    require(folder.is_dir() and not folder.is_symlink(), 'В проекте нужен каталог FastQ')
    groups, singles, files_seen = {}, [], set()
    for directory, children, files in os.walk(folder):
        children[:] = sorted(d for d in children if not d.startswith('.') and d.casefold() != 'trimmed')
        for filename in sorted(files):
            if filename.startswith('.') or not re.search(r'\.(fastq|fq|fas)(\.gz)?$',filename,re.I):
                continue
            p = Path(directory)/filename
            require(p.is_file() and p.stat().st_size and not any(ord(c)<32 for c in str(p)),
                    'Недоступный или пустой FASTQ: '+str(p))
            inode = (p.stat().st_dev,p.stat().st_ino)
            require(inode not in files_seen,'Дважды указан один файл FASTQ: '+str(p))
            files_seen.add(inode)
            name = stem(p)
            matches = list(re.finditer(r'(?:^|(?<=[._-]))R([12])(?=$|[._-])',name,re.I))
            if not matches:
                matches = list(re.finditer(r'(?<=[._-])([12])$',name))
            label = p.relative_to(folder).parent
            if mode == 'se' or not matches:
                require(mode != 'pe','Не найдена метка R1/R2: '+str(p))
                singles.append((str(label/name), {'SE':str(p)}))
                continue
            require(len(matches)==1,'Неоднозначная метка R1/R2: '+str(p))
            m=matches[0]
            # Retain the marker position: a_R1_b and a_b_R2 are different groups.
            key=(str(label),name[:m.start()],name[m.end():])
            sides=groups.setdefault(key,{})
            role='R'+m[1]
            require(role not in sides,'Повторный '+role+' для '+str(p))
            sides[role]=str(p)
    for (parent,left,right),roles in groups.items():
        require(set(roles)=={'R1','R2'},'Неполная пара R1/R2: '+', '.join(roles.values()))
        singles.append((str(Path(parent)/(left+'R1-R2'+right)),roles))
    require(singles,'В FastQ не найдены исходные прочтения')
    return [dict(id=f'J{i:04d}',label=label,roles=roles,mode='se' if 'SE' in roles else 'pe')
            for i,(label,roles) in enumerate(sorted(singles,key=lambda x:(x[0],sorted(x[1].values()))),1)]


def caller_settings(tool, values):
    extra={'model_path'} if tool=='clair3' else set()
    if tool == 'freebayes': extra.add('min_mapping_quality')
    require(isinstance(values,dict) and values.keys()<={f[0] for f in FIELDS[tool]}|extra,'Неизвестные параметры коллера')
    result={}
    for key,_,default,kind in FIELDS[tool]:
        result[key]=calling.option_value(values.get(key,default),kind)
        require(result[key] is not None,'Недопустимый параметр коллера: '+key)
    if tool == 'freebayes' and 'min_mapping_quality' in values:
        result['min_mapping_quality'] = calling.option_value(values['min_mapping_quality'], 'quality')
        require(result['min_mapping_quality'] is not None, 'FreeBayes: min_mapping_quality должен быть от 0 до 255')
    return result


def file_at(base,value):
    return str(calling.local_file(str(value),base))


def hisat_conversion(options):
    """Resolve the library's conversion status before scheduling or choosing index commands."""
    require(isinstance(options, dict), 'mapping_options должен быть объектом')
    options = dict(options)
    change = options.pop('base_change', None)
    require(change is None or isinstance(change, str), 'base_change должна быть строкой или null')
    change = (change or '').strip().upper()
    if 'conversion_status' in options:
        status = options.pop('conversion_status')
        require(status in ('none', 'unknown', 'confirmed'), 'conversion_status: none, unknown или confirmed')
    else:
        # Old plans record a chosen substitution but carry no evidence about library preparation.
        status = 'specified' if change else 'unknown'
    if status in ('specified', 'confirmed'):
        require(change in mapping.HISAT_BASE_CHANGES, 'Для режима HISAT-3N укажите base_change: C,T / T,C / A,G / G,A')
        options['base_change'] = change
        return 'hisat-3n', status, options
    require(not change, 'base_change противоречит статусу конверсии '+status)
    return 'hisat2', status, options


def validate_mapper_version(plan):
    """The mapper profile and caller policy in a frozen plan must agree with this build."""
    if plan.get('mapper') == 'mapme':
        mapme_adapter.check_plan_version(plan.get('tools'))
    mapme_queue.options(plan, plan.get('mapper'), 'mapme_group_size' in plan)
    if {'mapme_group_size', 'mapme_resume_from', 'mapme_dynamic_threads'}.intersection(plan):
        options = mapme_groups.options(plan, plan['mapper'], Path(plan['project']))
        require(all(plan[key] == value for key, value in options.items()),
                'Изменился путь к контрольным точкам MapMe. Создайте новый план.')


def bqsr_mode(cfg, project):
    """Use the same decision for preflight tool discovery and the frozen plan."""
    if 'bqsr' in cfg:
        return cfg['bqsr']
    if cfg.get('mapper') == 'mapme':
        sites = cfg.get('known_sites')
        if not (known_sites_candidates(project) if sites is None else sites):
            return 'skip'
    return 'required'


def prepare(config, project, tools, conda, *, resource_log=None):
    cfg=read_json(config)
    allowed={'schema_version','sample_id','mode','trimmer','mapper','caller','reference','metadata','config',
             'minimum_length','manual_trimming','mapping_options','calling_options','targets','normal_bam','resources','save_space',
             'library','platform','organism','assembly','mapq_model','mapme_index','known_sites','bqsr','read_libraries',
             'mapme_group_size','mapme_resume_from','mapme_merge_queue_mb','mapme_dynamic_threads','gem3_index'}
    require(isinstance(cfg,dict) and cfg.get('schema_version')=='2.0.0' and cfg.keys()<=allowed,'Неверные поля/версия полного цикла 2.0.0')
    base=Path(config).resolve().parent
    project=Path(project).resolve()
    tool,mapper,caller=cfg['trimmer'],cfg['mapper'],cfg['caller']
    require(tool in TRIMMERS and mapper in PROFILES and caller in FIELDS,'Неизвестная программа')
    options = cfg.get('mapping_options', {})
    require(isinstance(options, dict), 'mapping_options должен быть объектом')
    mapper_choice = {}
    if 'bqsr' not in cfg:
        cfg['bqsr'] = bqsr_mode(cfg, project)
        if cfg['bqsr'] == 'skip':
            mapper_choice['bqsr_skip_reason'] = 'Для BQSR не заданы и не найдены VCF известных вариантов.'
    if mapper == 'hisat-3n':
        requested = mapper
        mapper, status, options = hisat_conversion(options)
        mapper_choice = dict(requested_mapper=requested, conversion_status=status)
        if mapper == 'hisat2':
            require(mapper in tools, 'Для картирования без конверсии нужен HISAT2. Установите его в меню «Установка софта».')
    sample=mapping.text(cfg.get('sample_id',project.name),'sample_id')
    require(all(32<=ord(ch)<=126 for ch in sample) and '\\' not in sample,'SM в SAM должен содержать печатные ASCII-символы без обратной косой черты')
    require(type(cfg.get('save_space',False)) is bool,'save_space: true или false')
    jobs=raw_jobs(project,cfg.get('mode','auto'))
    mapper_choice.update(mapme_groups.options(cfg, mapper, base, job_count=len(jobs)))
    mapper_choice.update(mapme_queue.options(cfg, mapper, 'mapme_group_size' in mapper_choice))
    libraries=cfg.get('read_libraries',{})
    require(isinstance(libraries,dict) and libraries.keys()<={j['id'] for j in jobs},'Неизвестная дорожка в read_libraries')
    for job in jobs:
        lib=libraries.get(job['id'],'lib1')
        require(isinstance(lib,str) and re.fullmatch(r'[!-~]{1,100}',lib) and '\\' not in lib,'Недопустимый идентификатор библиотеки')
        job['library_id']=lib
    ref=file_at(base,cfg['reference'])
    require(Path(ref).suffix.lower() in ('.fa','.fasta','.fna','.fsa'),'Нужен несжатый FASTA')
    if mapper=='mapme':
        require('mapq_model' not in cfg, 'Полный цикл MapMe использует встроенную модель MAPQ; уберите mapq_model.')
        # Check the bytes once for the whole sample, before QC or indexing.
        reference_sha = digest(ref)
        mapme_adapter.check_reference_sha256(reference_sha)
        mapper_choice['mapme_reference_sha256'] = reference_sha
    if 'mapme_index' in cfg:
        require(mapper=='mapme' and isinstance(cfg['mapme_index'], str) and cfg['mapme_index'].strip(),
                'mapme_index должен указывать на каталог готового индекса MapMe')
        index = (base / cfg['mapme_index']).resolve()
        require(index.is_dir() and (index/'COMPLETE').is_file() and (index/'metadata.json').is_file(),
                f'Нет завершённого индекса MapMe в {index}')
        metadata = read_json(index/'metadata.json')
        require(isinstance(metadata, dict) and metadata.get('reference_sha256') == reference_sha,
                'Готовый индекс MapMe относится к другому референсу')
        mapper_choice['mapme_index'] = str(index)
    if 'gem3_index' in cfg:
        mapper_choice.update(gem3_index.prepare(cfg, base, ref, tools))
    resources=cfg.get('resources',{})
    require(isinstance(resources,dict),'resources должен быть объектом')
    resources=dict(resources)
    if mapper=='seqmap' and 'seqmap_memory_mb' in resources:
        mapping.integer(resources['seqmap_memory_mb'],64,1048576,'seqmap_memory_mb')
    ref_bytes = Path(ref).stat().st_size
    proposal = dict(mapper=mapper, ref_bytes=ref_bytes, limits=resources)
    try:
        observed = None
        if mapper == 'gem3-mapper':
            identity = dict(reference=calling.signature(ref), **gem3_index.executables(tools))
            observed = rm.history_floor(project, identity)
        proposal['cpu'] = cpu_limit()
        available, source = seqmap.memory_available_bytes()
        proposal.update(source=source, memory_mb=available // MIB)
        schedule_info = schedule(mapper, len(jobs), ref_bytes, resources, proposal['cpu'], proposal['memory_mb'],
                                 index_bytes=mapper_choice.get('gem3_index_bytes'), observed=observed)
        schedule_info['source'] = source
        # Picard is mandatory even if BQSR is skipped. The approved cap cannot
        # increase on resume, so reject an impossible JVM before processing reads.
        rm.java_memory('picard', schedule_info['memory_mb'])
        require(shutil.disk_usage(project).free >= schedule_info['minimum_free_mb'] * MIB,
                'Недостаточно свободного места в проекте')
    except (HistoryError, OSError) as error:
        if resource_log is not None:
            record_resource_failure(resource_log, 'preflight', error, proposal)
        raise
    if resource_log is not None:
        atomic(resource_log, encoded(dict(schedule_info, phase='preflight'), True))
    ref_info=inspect_reference(ref)['fields']
    organism=cfg.get('organism') or ref_info['organism']['value'] or 'unknown'
    assembly=cfg.get('assembly') or ref_info['assembly']['value'] or 'unknown'
    profile=dict(tool=mapper,reference=ref,sample_id=sample,library=cfg.get('library','dna'),
                 platform=cfg.get('platform','illumina'),organism=organism,assembly=assembly,
                 sort_memory_mb=schedule_info['sort_memory_mb'],threads=schedule_info['mapper_threads'],options=options)
    if mapper=='seqmap':
        from .seqmap_mapq import load_model, model_path
        require(all(j['mode']=='pe' for j in jobs) and profile['library']=='dna' and profile['platform']=='illumina',
                'Для SeqMap → BAM с калиброванным MAPQ нужны пары коротких Illumina DNA')
        require(re.fullmatch(r'[!-~]{1,64}',sample),'Для SeqMap задайте sample_id до 64 символов без пробелов')
        require(profile['options'].keys()<={'mismatches','indels'},'Параметры SeqMap: mismatches и indels')
        op=profile['options']
        indels=mapping.integer(op.get('indels',0),0,1,'indels')
        mm=mapping.integer(op.get('mismatches',2),0,5,'mismatches')
        op.update(indels=indels,mismatches=mm)
        model=cfg.get('mapq_model','grch38-pe148-indel1' if indels else 'grch38-pe148')
        model=model_path(model if model in ('grch38-pe148','grch38-pe148-indel1') else base/model)
        _,protocol=load_model(model)
        require((protocol['mismatches'],protocol['indels'])==(mm,indels) and protocol['reference_sha256']==digest(ref)
                and protocol['seqmap_sha256']==digest(Path(tools[mapper]['executable'])),'Модель MAPQ не соответствует SeqMap, режиму или референсу')
        profile['mapq_model']=str(model)
    else:
        for job in jobs:
            vals=dict(profile,mode=job['mode'],r1=job['roles'].get('R1',job['roles'].get('SE')))
            if job['mode']=='pe': vals['r2']=job['roles']['R2']
            validated=mapping.config(config,vals)
            profile['options']=validated['options']
    inputs={'reference':ref}
    for key in ('targets','normal_bam'):
        if cfg.get(key): inputs[key]=file_at(base,cfg[key])
    if caller=='strelka' and 'targets' in inputs:
        for name in ('bgzip','tabix'):
            require(os.access(Path(tools['samtools']['prefix'])/'bin'/name,os.X_OK),
                    'Strelka2 с BED требует '+name+' из HTSlib в окружении SAMtools')
    opt=caller_settings(caller,cfg.get('calling_options',{}))
    if mapper == 'mapme':
        mapper_choice['mapq_warning'] = mapme_adapter.WARNING
    require(caller!='vardict-java' or 'targets' in inputs,'Для VarDict нужен BED')
    require((opt.get('mode')=='somatic')==('normal_bam' in inputs),'В соматическом режиме Strelka2 укажите BAM нормы, FASTQ проекта относятся к опухоли')
    headers={}
    if 'normal_bam' in inputs:
        head=calling.bam_header(conda,tools['samtools']['prefix'],inputs['normal_bam'])
        require(head['sample']!=sample,'Образцы опухоли и нормы имеют одинаковый SM')
        headers['normal']=head
    if 'targets' in inputs or headers or caller=='speedseq':
        with tempfile.TemporaryDirectory(prefix='ngsme-reference-') as tmp:
            work=Path(tmp)
            fai=calling.sidecar(ref,'.fai')
            if fai: (work/'ref.fa.fai').symlink_to(fai)
            else:
                (work/'ref.fa').symlink_to(ref)
                proc=subprocess.run([tools['samtools']['executable'],'faidx','ref.fa'],cwd=work,capture_output=True,text=True)
                require(proc.returncode==0,'Не удалось проверить индекс FASTA: '+proc.stderr.strip())
            sizes=calling.reference_sizes(work,dict(headers=headers,tool=caller))
            if 'targets' in inputs: calling.prepare_bed(work,inputs['targets'],sizes,caller)
    if caller=='clair3':
        model=cfg.get('calling_options',{}).get('model_path',Path(tools[caller]['prefix'])/'bin/models'/opt['platform'])
        model=(base/model).resolve(); require(model.is_dir(),'Недоступна модель Clair3')
        opt['model_path']=str(model)
    md=cfg.get('metadata',{})
    if isinstance(md,str):
        mdpath=Path(file_at(base,md)); md=read_json(mdpath); md_base=mdpath.parent
    else: md_base=base
    require(isinstance(md,dict) and md.get('sample_id',sample)==sample,'Метаданные не соответствуют образцу')
    md=dict(md,sample_id=sample)
    md.setdefault('platform',profile['platform']); md.setdefault('data_state','raw')
    if md.get('adapter_fasta'):
        md['adapter_fasta']=file_at(md_base,md['adapter_fasta'])
        if not md.get('adapters'):
            from fastqc_analyzer.config import validate_metadata
            path=Path(md['adapter_fasta'])
            require(path.stat().st_size<=1024*1024,'FASTA адаптеров слишком велик')
            lines=path.read_text().split('>')
            require(not lines[0].strip(),'Неверный FASTA адаптеров')
            md['adapters']=[dict(name=part.splitlines()[0],sequence=''.join(part.splitlines()[1:]).upper()) for part in lines[1:]]
            validate_metadata(md)
    qc={'metadata':md,'parameters':{},'resources':{'threads':min(8,schedule_info['cpu']),'memory_mb':min(1024,schedule_info['memory_mb'])}}
    if 'manual_trimming' in cfg:
        require(isinstance(cfg['manual_trimming'],dict) and 'minimum_length' not in cfg,
                'Задайте операции и минимальную длину в одном объекте manual_trimming')
        qc.update(parameter_mode='manual',parameters=dict(cfg['manual_trimming']))
    if cfg.get('minimum_length') is not None: qc['parameters']['minimum_length']=mapping.integer(cfg['minimum_length'],1,1000000,'minimum_length')
    if cfg.get('config'): qc['config']=file_at(base,cfg['config'])
    from .quality_resources import resources as quality_resources
    sites=quality_resources(project,base,cfg,ref,tools['samtools']['executable'])
    return dict(schema_version='2.0.0',route_version=ROUTE,project=str(project),sample_id=sample,trimmer=tool,mapper=mapper,**mapper_choice,
                caller=caller,jobs=jobs,profile=profile,calling_options=opt,inputs=inputs,resources=schedule_info,
                tools=tools,conda=str(conda),save_space=cfg.get('save_space',False),qc=qc,limits=resources,
                known_sites=sites,bqsr=cfg.get('bqsr','required'),
                signatures={p:calling.signature(p) for p in (set(inputs.values())|set(sites)|{f for j in jobs for f in j['roles'].values()})})
