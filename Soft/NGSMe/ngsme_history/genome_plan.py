"""Preflight for a single biological sample, from raw files to a joint call."""
import math
import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

from fastqc_analyzer.variants import TRIMMERS
from . import calling, mapping, seqmap, mapme_adapter
from .caller_profiles import FIELDS
from .io import digest, read_json
from .mapping_selection import stem
from .quality_resources import candidates as known_sites_candidates
from .reference import inspect_reference
from .validation import require

ROUTE = 'reads_to_variants.v2'
MIB = 1024**2
# Preferred mapper threads, approximate private MiB per MiB of FASTA, fixed working set.
# These estimates include index access. The merge worker and sort memory are budgeted separately.
PROFILES = {
    'seqmap': (2, 0.05, 384), 'minimap2': (4, 2.5, 300), 'bwa': (4, 1.4, 256),
    'hisat2': (4, 1.5, 300), 'hisat-3n': (4, 3.0, 400), 'gem3-mapper': (4, 2.0, 384),
    'dragmap': (8, 8.0, 512), 'nextgenmap': (4, 3.0, 384), 'graphmap': (4, 5.0, 512),
    'mapme': (64, 0, 0),  # Uses its own adaptive RAM budget below.
}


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


def cpu_limit():
    count=len(os.sched_getaffinity(0)) if hasattr(os,'sched_getaffinity') else os.cpu_count() or 1
    root=Path('/sys/fs/cgroup')
    if Path('/proc/self/cgroup').is_file():
        for line in Path('/proc/self/cgroup').read_text().splitlines():
            if not line.startswith('0::'): continue
            rel=Path(line[3:].lstrip('/'))
            parents=[root]
            if '..' not in rel.parts:
                node=root/rel
                parents=[node,*[p for p in node.parents if p==root or root in p.parents]]
            for parent in parents:
                path=parent/'cpu.max'
                if path.is_file():
                    quota,period=path.read_text().split()
                    if quota!='max': count=min(count,max(1,int(quota)//int(period)))
    return count


def schedule(tool, count, ref_bytes, limits, cpu, ram):
    preferred,factor,fixed=PROFILES[tool]
    require(limits.keys() <= {'cpu','memory_mb','max_jobs','max_threads','sort_memory_mb','minimum_free_mb','seqmap_memory_mb'},
            'Неизвестная настройка ресурсов')
    for k,v in limits.items(): mapping.integer(v,1,2**30,k)
    cpu=min(cpu,limits.get('cpu',cpu))
    ram=min(ram,limits.get('memory_mb',ram))
    reserve=max(256,ram//5)
    merge_ram=128
    usable=ram-reserve-merge_ram
    # Single-vCPU hosts run merge and mapper by OS time sharing.
    map_cpu=max(1,cpu-1)
    tuning=limits.get('seqmap_memory_mb',512)
    sort_mb=mapping.integer(limits.get('sort_memory_mb',128),64,65536,'sort_memory_mb')
    threads=min(preferred, map_cpu, limits.get('max_threads',preferred))
    if tool == 'mapme':
        # One adaptive CPU process owns the index access and worker pool.
        # Finish each lane before the next to bound unsorted BAMs on disk; the
        # independent SAMtools merger can run throughout the following lane.
        # Native mapping and the subsequent SAMtools sort execute sequentially.
        # Native index builder reserves at least 256 MiB plus 16 MiB runtime.
        # Let it choose resident/external access using the actual dictionary.
        require(usable > 272 and usable >= sort_mb + 128,
                'Недостаточно RAM для MapMe и SAMtools после резерва системы и слияния BAM')
        return dict(cpu=cpu, memory_mb=ram, parallel_jobs=1, mapper_threads=threads,
                    mapme_memory_mb=usable, merge_threads=1, sort_memory_mb=sort_mb,
                    estimated_job_mb=usable, system_reserve_mb=reserve, merge_reserve_mb=merge_ram,
                    minimum_free_mb=limits.get('minimum_free_mb',256))
    base=fixed+math.ceil(ref_bytes/MIB*factor)
    if tool=='seqmap':
        # seqmap_bam also checks for a free GiB beyond the native cap and sort.
        base=max(base,1025-128)
    while True:
        # Native mapping, RG annotation and coordinate sort share a pipe on the common short-read mappers.
        helpers=2 if tool not in ('seqmap','graphmap','nextgenmap','gem3-mapper') else 0
        per_job=base+sort_mb+128+(threads*tuning if tool=='seqmap' else threads*32)
        if usable>=per_job and (threads+helpers<=map_cpu or threads==1): break
        require(threads>1,'Недостаточно доступной RAM для '+tool+f': нужно около {per_job+reserve+merge_ram} МиБ')
        threads-=1
    slots=min(count,limits.get('max_jobs',count),max(1,map_cpu//(threads+helpers)),usable//per_job)
    # With several input lanes distribute otherwise idle cores across more mapping jobs.
    if count>slots and limits.get('max_jobs',count)>slots and threads>1:
        candidate=max(1,threads//2)
        mem=base+sort_mb+128+(candidate*tuning if tool=='seqmap' else candidate*32)
        extra=min(count,limits.get('max_jobs',count),max(1,map_cpu//(candidate+helpers)),usable//mem)
        if extra>slots and extra*candidate>=slots*threads:
            threads,slots,per_job=candidate,extra,mem
    return dict(cpu=cpu,memory_mb=ram,parallel_jobs=slots,mapper_threads=threads,merge_threads=1,
                sort_memory_mb=sort_mb,estimated_job_mb=per_job,system_reserve_mb=reserve,merge_reserve_mb=merge_ram,
                seqmap_memory_mb=tuning,minimum_free_mb=limits.get('minimum_free_mb',256))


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
        version = plan.get('tools', {}).get('mapme', {}).get('version')
        require(version == 'mapme ' + mapme_adapter.VERSION,
                f'Для MapMe {mapme_adapter.VERSION} нужен новый план полного цикла. '
                f'Версия в сохранённом плане: {version or "не указана"}.')


def bqsr_mode(cfg, project):
    """Use the same decision for preflight tool discovery and the frozen plan."""
    if 'bqsr' in cfg:
        return cfg['bqsr']
    if cfg.get('mapper') == 'mapme':
        sites = cfg.get('known_sites')
        if not (known_sites_candidates(project) if sites is None else sites):
            return 'skip'
    return 'required'


def prepare(config, project, tools, conda):
    cfg=read_json(config)
    allowed={'schema_version','sample_id','mode','trimmer','mapper','caller','reference','metadata','config',
             'minimum_length','manual_trimming','mapping_options','calling_options','targets','normal_bam','resources','save_space',
             'library','platform','organism','assembly','mapq_model','known_sites','bqsr','read_libraries'}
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
    libraries=cfg.get('read_libraries',{})
    require(isinstance(libraries,dict) and libraries.keys()<={j['id'] for j in jobs},'Неизвестная дорожка в read_libraries')
    for job in jobs:
        lib=libraries.get(job['id'],'lib1')
        require(isinstance(lib,str) and re.fullmatch(r'[!-~]{1,100}',lib) and '\\' not in lib,'Недопустимый идентификатор библиотеки')
        job['library_id']=lib
    ref=file_at(base,cfg['reference'])
    require(Path(ref).suffix.lower() in ('.fa','.fasta','.fna','.fsa'),'Нужен несжатый FASTA')
    ref_info=inspect_reference(ref)['fields']
    organism=cfg.get('organism') or ref_info['organism']['value'] or 'unknown'
    assembly=cfg.get('assembly') or ref_info['assembly']['value'] or 'unknown'
    resources=cfg.get('resources',{})
    require(isinstance(resources,dict),'resources должен быть объектом')
    resources=dict(resources)
    if mapper=='seqmap' and 'seqmap_memory_mb' in resources:
        mapping.integer(resources['seqmap_memory_mb'],64,1048576,'seqmap_memory_mb')
    schedule_info=schedule(mapper,len(jobs),os.stat(ref).st_size,resources,cpu_limit(),seqmap.memory_available_bytes()[0]//MIB)
    require(shutil.disk_usage(project).free>=schedule_info['minimum_free_mb']*MIB,'Недостаточно свободного места в проекте')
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
