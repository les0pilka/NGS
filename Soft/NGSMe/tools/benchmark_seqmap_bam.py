"""Measure the existing converter on saved native HG001 output; do not remap.

The optional indexed-header implementation exists only in this benchmark.
It must produce identical dictionaries, reference SHA256 and BAM records.
No production modules or original inputs are modified. Linux/WSL only.
"""
import argparse
import cProfile
import hashlib
import io
import json
import os
from pathlib import Path
import pstats
import re
import resource
import shutil
import statistics
import subprocess
import sys
import time

from ngsme_history import seqmap_bam as b


class IndexedHeaderReference(b.Reference):
    """Experiment: read headings just before FAI offsets, hash in large blocks.

    This intentionally accepts only a heading immediately before the first
    sequence line. The benchmark compares it to the production reader, rather
    than silently substituting it for general FASTA parsing.
    """
    def __init__(self, path):
        self.path=Path(path);self.index={};self.headings={}
        for line in Path(str(path)+'.fai').read_text(encoding='ascii').splitlines():
            name,length,offset,bases,width=line.split('\t')[:5]
            b.require(name not in self.index,'Duplicate FAI name')
            self.index[name]=tuple(map(int,(length,offset,bases,width)))
        with self.path.open('rb') as f:
            for name,(_,offset,_,_) in self.index.items():
                begin=max(0,offset-4099);f.seek(begin);prefix=f.read(offset-begin)
                b.require(prefix.endswith(b'\n'),'Unsupported FASTA header placement')
                heading=prefix.rsplit(b'\n',2)[-2]
                b.require(heading.startswith(b'>') and b'\r' not in heading,'Unsupported FASTA header placement')
                full=heading[1:].decode('ascii');b.safe_text(full)
                b.require(full.split()[0]==name and full not in self.headings,'FAI/header mismatch')
                b.require(re.fullmatch(r'[!-)+-<>-~][!-~]*',name) is not None,'Invalid SAM reference name')
                self.headings[full]=name
        b.require(self.index and len(self.headings)==len(self.index),'Empty reference')
        self.sha256=b.digest(self.path)
        self.stream=self.path.open('rb')


def measure(label, fn, stages):
    wall=time.perf_counter();cpu=time.process_time();before=resource.getrusage(resource.RUSAGE_CHILDREN)
    result=fn();after=resource.getrusage(resource.RUSAGE_CHILDREN)
    stages[label]=dict(wall_seconds=time.perf_counter()-wall,python_cpu_seconds=time.process_time()-cpu,
                       child_cpu_seconds=after.ru_utime+after.ru_stime-before.ru_utime-before.ru_stime)
    return result


def worker(args):
    source=args.source.resolve();out=args.output.resolve();out.mkdir(parents=True,exist_ok=False)
    report=json.loads((source/'report.json').read_text());settings=argparse.Namespace(**report['settings'])
    for folder in ('inputs','logs','temporary'):(out/folder).mkdir()
    for rel in ('R1.eland','R2.eland','inputs/R1.fastq','inputs/R2.fastq','inputs/reference.fa.fai'):
        shutil.copyfile(source/rel,out/rel)
    os.symlink((source/'inputs/reference.fa').resolve(),out/'inputs/reference.fa')
    stages={};cls=b.Reference if args.worker=='baseline' else IndexedHeaderReference
    reference=measure('reference_initialization',lambda:cls(out/'inputs/reference.fa'),stages)
    runner=b.Processes(out,120)
    try:
        assert reference.sha256==report['reference_sha256']
        dictionaries=hashlib.sha256(json.dumps([reference.index,reference.headings],sort_keys=True).encode()).hexdigest()
        metrics,verification=measure('conversion_with_sort_verification_index',
            lambda:b.convert_to_bam(settings,out,reference,runner,report['selection']),stages)
        assert verification['fingerprint']==report['verification']['fingerprint'],'BAM records changed'
        assert metrics==report['alignments'],'Alignment interpretation changed'
        final_sha=measure('final_reference_sha256',lambda:b.digest(reference.path),stages)
        assert final_sha==reference.sha256
        if args.profile:
            # Profile a separate parsing/statistics pass; excluded from timed stages.
            profile=cProfile.Profile();profile.enable();observed=b.summarize(out,reference,settings.mismatches);profile.disable()
            assert observed==metrics
            profile.dump_stats(str(out/'summarize.prof'))
            stream=io.StringIO();pstats.Stats(profile,stream=stream).strip_dirs().sort_stats('cumulative').print_stats(30)
            (out/'summarize-profile.txt').write_text(stream.getvalue())
        result=dict(mode=args.worker,stages=stages,python_peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                    max_child_rss_kib=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
                    reference_sha256=reference.sha256,dictionaries_sha256=dictionaries,
                    fingerprint=verification['fingerprint'],reads=report['selection']['reads'],
                    records_and_interpretation_identical=True,
                    total_measured_wall_seconds=sum(s['wall_seconds'] for s in stages.values()),
                    total_measured_python_cpu_seconds=sum(s['python_cpu_seconds'] for s in stages.values()))
        (out/'timing.json').write_text(json.dumps(result,indent=2)+'\n')
        print(json.dumps(result),flush=True)
    finally:
        runner.stop();reference.close()


def memory_snapshot():
    return {line.split(':')[0]:line.split(':',1)[1].strip() for line in Path('/proc/meminfo').read_text().splitlines()
            if line.startswith(('MemTotal:','MemAvailable:','Cached:','AnonPages:','SwapFree:'))}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--repeats',type=int,default=3);p.add_argument('--worker',choices=('baseline','indexed-headings'))
    p.add_argument('--profile',action='store_true');a=p.parse_args()
    if a.worker:return worker(a)
    b.require(1<=a.repeats<=5,'Use 1..5 bounded repetitions')
    out=a.output.resolve();out.mkdir(parents=True,exist_ok=False)
    original=json.loads((a.source/'report.json').read_text())
    before=memory_snapshot();started=time.perf_counter()
    # Warm the file cache once. Do not flush the system cache or alter other jobs.
    assert b.digest(a.source/'inputs/reference.fa')==original['reference_sha256']
    warm_seconds=time.perf_counter()-started
    entries=[];commands=[]
    for iteration in range(a.repeats):
        for mode in ('baseline','indexed-headings'):
            dest=out/f'{mode}-{iteration+1}'
            cmd=[sys.executable,str(Path(__file__).resolve()),'--source',str(a.source.resolve()),'--output',str(dest),'--worker',mode]
            if iteration==0:cmd+=['--profile']
            with (out/f'{mode}-{iteration+1}.log').open('w') as log:
                r=subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,timeout=180)
            commands.append(dict(argv=cmd,exit_code=r.returncode))
            (out/'commands.json').write_text(json.dumps(commands,indent=2))
            b.require(r.returncode==0,f'Worker failed: {dest}; inspect log')
            item=json.loads((dest/'timing.json').read_text());entries.append(item)
            print(json.dumps(dict(mode=mode,iteration=iteration+1,wall=item['total_measured_wall_seconds'],
                                  python_peak_rss_kib=item['python_peak_rss_kib'])),flush=True)
    assert len({r['dictionaries_sha256'] for r in entries})==1
    assert len({json.dumps(r['fingerprint'],sort_keys=True) for r in entries})==1
    summary={}
    for mode in ('baseline','indexed-headings'):
        items=[r for r in entries if r['mode']==mode]
        summary[mode]=dict(median_wall_seconds=statistics.median(r['total_measured_wall_seconds'] for r in items),
                           median_python_cpu_seconds=statistics.median(r['total_measured_python_cpu_seconds'] for r in items),
                           max_python_rss_kib=max(r['python_peak_rss_kib'] for r in items),
                           stages={k:statistics.median(r['stages'][k]['wall_seconds'] for r in items) for k in items[0]['stages']})
    result=dict(schema_version='1.0.0',source=str(a.source.resolve()),warmup_sha256_seconds=warm_seconds,
                repetitions=a.repeats,cache_policy='warm filesystem cache; baseline then candidate, interleaved',
                summary=summary,runs=entries,reference_and_bam_equal=True,memory_before=before,memory_after=memory_snapshot(),
                measurement_scope='Each worker process RSS separately; not combined pipeline/WSL peak. No remapping.',
                prototype_sha256=b.digest(Path(b.__file__)),benchmark_sha256=b.digest(Path(__file__)),
                production_code_modified=False)
    (out/'benchmark.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(summary),flush=True)


if __name__=='__main__':main()
