"""Opt-in real SeqMap equivalence gate, then end-to-end 1/2/4 measurements.

No mocked mapper. Requires Linux, SeqMap 1.0.13, Conda and installed current wheel.
Retains inputs, native commands, every run and sampled process-tree memory.
"""
import argparse
from collections import Counter
import hashlib
import json
import os
from pathlib import Path
import platform
import random
import shutil
import subprocess
import time

from ngsme_history.io import atomic, encoded, digest, read_json
from ngsme_history.seqmap import HEADER, records
from ngsme_history.writer import History


def save(path, value): atomic(path, encoded(value, True))


def alignments(path):
    with path.open('r', encoding='ascii') as f:
        assert f.readline().rstrip('\n') == HEADER
        return Counter(tuple(row.rstrip('\n').split('\t')) for row in f)


def multiset_hash(rows):
    h=hashlib.sha256()
    for row,count in sorted(rows.items()):h.update(encoded([row,count]))
    return h.hexdigest()


def process_memory(root):
    processes={}
    for directory in Path('/proc').iterdir():
        if not directory.name.isdigit():continue
        try:
            status=dict(line.split(':',1) for line in (directory/'status').read_text().splitlines())
            processes[int(directory.name)]=(int(status['PPid']),int(status.get('VmRSS','0 kB').split()[0]),directory)
        except (OSError,KeyError,ValueError):continue
    owned={root}; previous=-1
    while previous!=len(owned):
        previous=len(owned);owned.update(pid for pid,(ppid,_,_) in processes.items() if ppid in owned)
    rss=pss=native=0
    for pid in owned:
        if pid not in processes:continue
        _,value,directory=processes[pid];rss+=value
        try:
            command=(directory/'cmdline').read_bytes().split(b'\0')
            native+=bool(command and command[0].endswith(b'/seqmap') and b'/output_all_matches' in command)
            for line in (directory/'smaps_rollup').read_text().splitlines():
                if line.startswith('Pss:'):pss+=int(line.split()[1])
        except OSError:pass
    return dict(rss_kib=rss,pss_kib=pss,native_seqmap=native,processes=len(owned))


def ngsme_run(root, project, cfg, label, measure=False):
    checks=project/'Validation';checks.mkdir(exist_ok=True)
    config=checks/(label+'.json');save(config,cfg)
    before=set((project/'Mapping').glob('*'))
    argv=['bash',str(root/'ngsme.sh'),'--map','--project',project.name,'--config',str(config)]
    env=dict(os.environ,TERM='dumb'); start=time.monotonic();samples=[]
    with (checks/(label+'.stdout.log')).open('wb') as out,(checks/(label+'.stderr.log')).open('wb') as err:
        p=subprocess.Popen(argv,stdout=out,stderr=err,env=env)
        while p.poll() is None:
            if measure:samples.append(dict(seconds=time.monotonic()-start,**process_memory(p.pid)))
            if time.monotonic()-start>900:
                p.terminate();p.wait(timeout=30);raise RuntimeError('Validation timeout: '+label)
            time.sleep(.05)
        rc=p.wait()
    elapsed=time.monotonic()-start
    fresh=set((project/'Mapping').glob('*'))-before
    record=dict(argv=argv,exit_code=rc,wall_seconds=elapsed,label=label,
                memory_method='sampled sum across complete descendant tree; RSS double-counts shared pages; PSS apportions them',
                sampling_sleep_seconds=.05,samples_count=len(samples),
                max_rss_mib=max((s['rss_kib'] for s in samples),default=0)/1024,
                max_pss_mib=max((s['pss_kib'] for s in samples),default=0)/1024,
                max_native_processes=max((s['native_seqmap'] for s in samples),default=0))
    if samples:save(checks/(label+'.memory-samples.json'),samples)
    save(checks/(label+'.measurement.json'),record)
    assert rc==0,(label,rc,str(checks/(label+'.stderr.log')))
    assert len(fresh)==1,(label,fresh)
    d=fresh.pop();report=read_json(d/'mapping-report.json')
    assert report['status']=='succeeded',(label,report)
    assert report['seqmap_execution']['max_active_processes']<=cfg['processes']
    assert report['seqmap_merge']['status']=='verified'
    record['directory']=str(d);record['alignment_rows']=report['seqmap_merge']['alignment_rows']
    save(checks/(label+'.measurement.json'),record)
    print(json.dumps(record,ensure_ascii=False),flush=True)
    return d,record


def control_data(folder):
    folder.mkdir(parents=True)
    rng=random.Random(502);sequence=''.join(rng.choices('ACGT',k=30000))
    reference=folder/'control genome.fa'
    reference.write_text('>chrA full original description\n'+sequence+'\n>repeat duplicate region\n'+sequence[1000:2000]+'\n')
    complement=str.maketrans('ACGT','TGCA')
    reads=[sequence[:80],sequence[-80:],sequence[1000:1080],sequence[1000:1080],
           sequence[1300:1380].translate(complement)[::-1]]
    for length in (60,80,100,148):
        s=sequence[3000+length:3000+2*length];reads.append(s)
        reads.append(s[:40]+('A' if s[40]!='A' else 'C')+s[41:])
        reads.append(s[:40]+('A' if s[40]!='A' else 'C')+s[40:])
        reads.append(s[:40]+s[41:]);reads.append(s[:20]+'N'+s[21:])
    reads+=[''.join(rng.choices('ACGT',k=80)),'N'*80]
    files={}
    for name,values in [('mixed',reads),('short',[sequence[i:i+20] for i in range(100,900,100)]),
                        ('zero',[''.join(rng.choices('ACGT',k=80)) for _ in range(8)])]:
        path=folder/(name+'.fastq')
        with path.open('wb') as f:
            for i,s in enumerate(values):
                # Repeated original IDs, full headers and plus descriptions are intentional.
                header=f'duplicate/{i%2+1} original description ordinal={i+1}'
                f.write(('@'+header+'\n'+s+'\n+'+header+'\n'+len(s)*'I'+'\n').encode())
        files[name]=path
    return reference,files


def proof(root,project,binary):
    checks=project/'Validation';checks.mkdir(exist_ok=True)
    reference,files=control_data(project/'Controls')
    result={'status':'running','reference_sha256':digest(reference),'binary_sha256':digest(binary),
            'comparison':'multiset of all seven native TSV fields, including repeated rows; not output row order',
            'cases':[]}
    for name,indels in [('mixed',0),('mixed',1),('mixed',2),('short',0),('zero',0)]:
        case=f'proof-{name}-indels{indels}';folder=checks/case;folder.mkdir()
        fasta=folder/'all probes.fa'
        with fasta.open('wb') as f:
            for i,record in enumerate(records(files[name]),1):f.write(f'>probe{i}\n'.encode()+record[1])
        # The direct baseline also avoids SeqMap's allocation-based RAM probe.
        # It is still the unmodified native executable on the complete read set.
        argv=[str(binary),'2',str(fasta),str(reference),str(folder/'sequential.tsv'),'/output_all_matches',f'/allow_insdel:{indels}', '/available_memory:1024']
        with (folder/'stdout.log').open('wb') as out,(folder/'stderr.log').open('wb') as err:
            completed=subprocess.run(argv,stdout=out,stderr=err,timeout=60)
        save(folder/'command.json',dict(argv=argv,exit_code=completed.returncode,cwd=str(Path.cwd())))
        assert completed.returncode==0
        baseline=alignments(folder/'sequential.tsv'); cases=[]
        if name=='zero':assert not baseline
        for n in (1,2,4):
            cfg=dict(tool='seqmap',mode='se',r1=str(files[name]),reference=str(reference),organism='Synthetic control',
                     assembly='deterministic-502',sample_id=case,processes=n,threads=1,options=dict(mismatches=2,indels=indels))
            directory,measurement=ngsme_run(root,project,cfg,case+f'-p{n}')
            observed=alignments(directory/'matches.tsv')
            assert observed==baseline,(case,n,'native alignment multiset differs')
            assert digest(directory/'inputs/R1.fastq')==digest(files[name])
            assert digest(directory/'inputs/reference.fa')==digest(reference)
            split=read_json(directory/'seqmap-split.json')
            assert b''.join((directory/c['directory']/'reads.fastq').read_bytes() for c in split['chunks'])==files[name].read_bytes()
            cases.append(dict(processes=n,directory=str(directory),equivalent=True,alignment_rows=sum(observed.values())))
        result['cases'].append(dict(name=case,baseline_command=argv,reads=sum(1 for _ in records(files[name])),
                                    baseline_rows=sum(baseline.values()),multiset_sha256=multiset_hash(baseline),runs=cases))
        save(checks/'equivalence.json',result)
    state,_,damage=History(project).read(verify=True)
    assert damage is None and not state.steps.keys()-state.finished.keys()
    result['status']='passed';save(checks/'equivalence.json',result)
    print('EQUIVALENCE GATE PASSED',flush=True)


def benchmark(root,project,reference,reads,resume=False):
    assert read_json(project/'Validation/equivalence.json')['status']=='passed','Equivalence gate must pass first'
    folder=project/'BenchmarkInputs'
    if not resume:
        folder.mkdir()
        shutil.copyfile(reference,folder/'reference.fa');shutil.copyfile(reads,folder/'R1.fastq')
    total=sum(1 for _ in records(reads))
    data=dict(scope='10000 real human R1 reads as SE; full supplied chromosome 22 FASTA in every process; not whole human genome',
              reference_source=str(reference),reads_source=str(reads),read_count=total,
              reference_sha256=digest(reference),reads_sha256=digest(reads),
              platform=platform.platform(),cpu_count=os.cpu_count(),meminfo=Path('/proc/meminfo').read_text(),
              cpuinfo=Path('/proc/cpuinfo').read_text().split('\n\n')[0],
              order=[1,2,4,4,2,1],repetitions=2,cache_policy='No privileged cache drop; existing/warm filesystem cache; forward then reverse order',runs=[])
    assert total==10000,total
    if resume:
        previous=read_json(project/'Validation/benchmark.json')
        assert previous['reference_sha256']==data['reference_sha256'] and previous['reads_sha256']==data['reads_sha256']
        data['runs']=previous['runs']
    baseline=alignments(Path(data['runs'][0]['directory'])/'matches.tsv') if data['runs'] else None
    for index,n in enumerate(data['order']):
        if index<len(data['runs']):continue
        cfg=dict(tool='seqmap',mode='se',r1=str(folder/'R1.fastq'),reference=str(folder/'reference.fa'),
                 organism='Homo sapiens',assembly='GRCh38.p14 chromosome 22 only',sample_id='human-10000-R1',
                 processes=n,threads=1,options=dict(mismatches=2,indels=0))
        label=f'benchmark-p{n}'+('-repeat2' if index>=3 else '')
        directory,measurement=ngsme_run(root,project,cfg,label,measure=True)
        rows=alignments(directory/'matches.tsv')
        if baseline is None:baseline=rows
        assert rows==baseline,('human equivalence',n)
        measurement.update(processes=n,equivalent=True,multiset_sha256=multiset_hash(rows))
        data['runs'].append(measurement);save(project/'Validation/benchmark.json',data)
    data['status']='passed';save(project/'Validation/benchmark.json',data)


def main():
    from fastqc_analyzer import __build__
    if not __build__.startswith('ngsme-0.5.2'):
        raise SystemExit('Архивный тест разделения SeqMap предназначен для релиза 0.5.2. В 0.5.3 используйте validate_mapping_batch_linux.py.')
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path,required=True)
    p.add_argument('--project',default='SeqMap 0.5.2 validation')
    p.add_argument('--seqmap',type=Path,required=True)
    p.add_argument('--benchmark-reference',type=Path);p.add_argument('--benchmark-reads',type=Path)
    args=p.parse_args();root=args.root.resolve();project=root/'projects'/args.project
    project.mkdir(parents=True);(project/'FastQ').mkdir();(project/'FASTA').mkdir()
    proof(root,project,args.seqmap.resolve())
    if args.benchmark_reference and args.benchmark_reads:
        benchmark(root,project,args.benchmark_reference.resolve(),args.benchmark_reads.resolve())
    print('VALIDATION PROJECT: '+str(project),flush=True)


if __name__=='__main__':main()
