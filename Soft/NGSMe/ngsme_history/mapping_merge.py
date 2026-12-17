"""Checked merging with explicit per-dataset provenance and bounded memory."""
import hashlib
import json
import os
from pathlib import Path

from .io import atomic,read_json
from .validation import require
from . import seqmap


def qualified_name(job_id,name):
    value=job_id+':'+name
    return value if len(value)<=254 else job_id+':sha256:'+hashlib.sha256(name.encode('ascii')).hexdigest()


def common_sample(plan):
    sample=plan['settings'].get('sample_id')
    require(isinstance(sample,str) and sample.strip(),'Не задан общий sample_id')
    require(plan['jobs'] and all(j.get('sample_id')==sample for j in plan['jobs']),
            'Задания должны относиться к одному биологическому образцу (общий sample_id)')
    return sample


def namespace_sam(source,target,job,reference,check=lambda:None):
    """Keep native SAM intact; annotate a separate SAM for sorting/merging."""
    with Path(source).open(encoding='utf-8') as inp,Path(target).open('w',encoding='utf-8',newline='\n') as out:
        return namespace_records(inp, out, job, reference, check)


def namespace_records(inp, out, job, reference, check):
    """Validate the dictionary and write provenance-tagged records to a file or pipe."""
    header=[];seen={};rows=0;started=False
    library = job.get('library_id')
    rg = 'RG:Z:' + job['id']
    def write_header(out):
        require(seen==reference,'Словарь референса SAM отличается от выбранного FASTA')
        if library is not None:
            # A MapMe BAM already has this lane's RG. Never relabel a swapped BAM.
            groups = [line for line in header if line.startswith('@RG\t')]
            require(len(groups) == 1, 'MapMe: ожидается одна группа прочтений @RG')
            tags = dict(x.split(':', 1) for x in groups[0].rstrip('\n').split('\t')[1:])
            require((tags.get('ID'), tags.get('SM'), tags.get('LB')) == (job['id'], job['sample_id'], library),
                    'MapMe: ID/SM/LB в нативном BAM расходятся с заданием')
            out.writelines(header)
            return
        for line in header:
            if not line.startswith('@RG\t'):out.write(line)
        out.write(f"@RG\tID:{job['id']}\tSM:{job['sample_id']}\n")
    for line in inp:
        check();require(line.endswith('\n'),'Оборванная строка SAM')
        if line.startswith('@') and not started:
            header.append(line)
            if line.startswith('@SQ\t'):
                fields=dict(x.split(':',1) for x in line.rstrip('\n').split('\t')[1:])
                require(fields['SN'] not in seen,'Повторный SN в SAM');seen[fields['SN']]=int(fields['LN'])
            continue
        if not started:write_header(out);started=True
        fields=line.rstrip('\n').split('\t');require(len(fields)>=11,'Неполная запись SAM')
        original=fields[0];require(original!='*','SAM не содержит имени прочтения')
        require(not any(x.startswith(('zq:','zi:')) for x in fields[11:]),'Картировщик уже использует служебные zq/zi')
        fields[0]=qualified_name(job['id'],original)
        if library is not None:
            require([x for x in fields[11:] if x.startswith('RG:')] == [rg],
                    'MapMe: неверный RG записи нативного BAM')
        else:
            fields=fields[:11]+[x for x in fields[11:] if not x.startswith('RG:')]+[rg]
        fields += ['zi:Z:'+job['id'],'zq:Z:'+original]
        out.write('\t'.join(fields)+'\n');rows+=1
    if not started:write_header(out)
    return rows


def fingerprint_add(value,fields):
    # PG is rewritten by samtools merge to resolve program-header collisions.
    canonical=fields[:11]+sorted(x for x in fields[11:] if not x.startswith('PG:'))
    number=int.from_bytes(hashlib.sha256('\t'.join(canonical).encode('utf-8')).digest(),'big')
    value['rows']+=1;value['sum']=(value['sum']+number)%(1<<256);value['xor']^=number


def scan_bam(runner,d,relative,tools,expected,job_ids,label,sample_id,libraries=None):
    values={j:{'rows':0,'sum':0,'xor':0,'primary_mapped':0} for j in job_ids};sequences={};groups={};order={}
    previous=(-1,-1)
    def accept(raw):
        nonlocal previous
        fields=raw.decode('utf-8').rstrip('\n').split('\t')
        if fields[0]=='@SQ':
            tags=dict(x.split(':',1) for x in fields[1:]);require(tags['SN'] not in sequences,'Повторный @SQ')
            sequences[tags['SN']]=int(tags['LN']);order[tags['SN']]=len(order);return
        if fields[0]=='@RG':
            tags=dict(x.split(':',1) for x in fields[1:]);identifier=tags['ID']
            require(identifier not in groups and tags.get('SM')==sample_id,'Неверный образец SM или повторный RG в BAM')
            if libraries:
                require(identifier in libraries and tags.get('LB') == libraries[identifier],
                        'Неверная библиотека LB в BAM')
            groups[identifier]=tags['SM'];return
        if fields[0].startswith('@'):return
        require(len(fields)>=11,'Повреждённая запись BAM')
        tags={x[:2]:x[5:] for x in fields[11:] if x.startswith(('RG:Z:','zi:Z:','zq:Z:'))}
        group=tags.get('RG');require(group in values and tags.get('zi')==group and 'zq' in tags,'Потеря происхождения BAM')
        flag=int(fields[1])
        require(not flag & 4,'В BAM обнаружена запись с флагом UNMAP (0x4)')
        if not flag & 0x900: values[group]['primary_mapped']+=1
        require(fields[0]==qualified_name(group,tags['zq']),'Имя BAM не соответствует исходному имени')
        coordinate=(order[fields[2]],int(fields[3])) if fields[2]!='*' else (len(order),0)
        require(coordinate>=previous,'BAM не отсортирован по координате');previous=coordinate
        fingerprint_add(values[group],fields)
    prefix=tools['samtools']['prefix'];binary=str(Path(prefix)/'bin/samtools')
    runner.stream(label,[binary,'view','-h',relative],prefix,d,accept)
    require(sequences==expected and set(job_ids)==set(groups),'Неверные @SQ/@RG в BAM')
    return values


def merge_bam(runner,d,plan):
    sample=common_sample(plan)
    tools=plan['tools'];reference=plan['reference']['sequences'];ids=[j['id'] for j in plan['jobs']]
    libraries = {j['id']: j['library_id'] for j in plan['jobs'] if 'library_id' in j}
    baseline={};paths=[]
    for job in plan['jobs']:
        relative=job['directory']+'/alignments.sorted.bam';paths.append(relative)
        baseline.update(scan_bam(runner,d,relative,tools,reference,[job['id']],'verify-'+job['id'],sample,libraries))
    atomic(d/'merge-inputs.txt',('\n'.join(paths)+'\n').encode('utf-8'))
    prefix=tools['samtools']['prefix'];binary=str(Path(prefix)/'bin/samtools');threads=max(0,plan['settings']['threads']-1)
    runner.command('merge',[binary,'merge','-@',str(threads),'-o','.combined.bam','-b','merge-inputs.txt'],prefix,d,expected=['.combined.bam'])
    runner.command('check-merged',[binary,'quickcheck','-v','.combined.bam'],prefix,d)
    observed=scan_bam(runner,d,'.combined.bam',tools,reference,ids,'verify-merged',sample,libraries)
    require(observed==baseline,'Объединённый BAM отличается по записям/группам/контрольным суммам')
    for job in plan['jobs']:
        reads=job['counts']['total_reads']
        require(observed[job['id']]['primary_mapped']<=reads,'Число первичных выравниваний превышает число входных прочтений')
        observed[job['id']]['input_reads']=reads
        if libraries:
            observed[job['id']]['library_id'] = libraries[job['id']]
    runner.command('index-merged',[binary,'index','-c','.combined.bam'],prefix,d,expected=['.combined.bam.csi'])
    runner.command('flagstat-merged',[binary,'flagstat','-O','json','.combined.bam'],prefix,d,stdout='flagstat.json',expected=['flagstat.json'])
    runner.check();os.replace(d/'.combined.bam',d/'combined.bam');os.replace(d/'.combined.bam.csi',d/'combined.bam.csi')
    return {'format':'BAM','sample_id':sample,'files':['combined.bam','combined.bam.csi','flagstat.json'],
            'records':sum(v['rows'] for v in observed.values()),'per_job':observed,'mapped_only':True,
            'input_reads':sum(v['input_reads'] for v in observed.values()),
            'primary_mapped':sum(v['primary_mapped'] for v in observed.values()),
            'verification':'reference dictionary; one common SM; distinct RG/zi/zq; coordinate order; counts and two commutative SHA256 accumulators; excludes PG tags'}


def merge_seqmap(runner,d,plan):
    sample=common_sample(plan)
    rows=0;per_job={};target=d/'.combined.tsv';cols=seqmap.HEADER+'\tdataset_id\tsample_id\toriginal_probe_id\toriginal_read_id\toriginal_header_json\n'
    with target.open('w',encoding='utf-8',newline='\n') as out:
        out.write(cols)
        for job in plan['jobs']:
            folder=d/job['directory'];marker=read_json(folder/'seqmap-validation.json')
            require(marker['status']=='verified','Результат SeqMap не проверен')
            count=0;audit={}
            for fields,original,header in seqmap.validated_rows(folder,runner.check,audit=audit):
                pid=fields[3];fields[3]=job['id']+':'+pid
                out.write('\t'.join(fields+[job['id'],job['sample_id'],pid,original,json.dumps(header,ensure_ascii=True)])+'\n')
                count+=1;rows+=1
            require(audit['matches_sha256']==marker['matches_sha256'],'Изменён результат SeqMap')
            require(count==marker['alignment_rows'],'Потеря строк SeqMap');per_job[job['id']]=count
        out.flush();os.fsync(out.fileno())
    runner.check();os.replace(target,d/'combined.tsv')
    return {'format':'NGSMe SeqMap batch TSV 1.0','sample_id':sample,'files':['combined.tsv'],'records':rows,'per_job':per_job,
            'verification':'strict native seven-column TSV; exact record counts; original identifiers and namespaced probe IDs'}
