"""Real WSL/Linux smoke test through the Bash entry point. Requires installed Conda tools."""
import argparse
from datetime import datetime
import gzip
import json
from pathlib import Path
import random
import subprocess
import sys
from uuid import uuid4

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from ngsme_history.io import digest, read_json
from ngsme_history.writer import History


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,required=True)
    a=p.parse_args()
    root=a.root.resolve()
    project=root/'projects'/('Cycle 061 control '+uuid4().hex[:8])
    raw=project/'FastQ'; raw.mkdir(parents=True)
    ref=project/'FASTA/control genome.fa'; ref.parent.mkdir()
    rng=random.Random(610)
    sequence=''.join(rng.choices('ACGT',k=36000))
    ref.write_text('>chr1\n'+'\n'.join(sequence[i:i+60] for i in range(0,len(sequence),60))+'\n')
    pos=18000; alt='C' if sequence[pos-1]!='C' else 'T'
    table=str.maketrans('ACGT','TGCA')
    for lane in range(4):
        template=f'CONTROL_L00{lane+1}_R{{}}_001.fastq.gz'
        with gzip.open(raw/template.format(1),'wt') as f1,gzip.open(raw/template.format(2),'wt') as f2:
            for i in range(2600):
                left=rng.randrange(len(sequence)-500); right=left+rng.randrange(140,320)
                for role,(out,x) in enumerate(((f1,left),(f2,right)),1):
                    seq=list(sequence[x:x+100])
                    if i%2 and x<=pos-1<x+100: seq[pos-1-x]=alt
                    seq=''.join(seq)
                    if role==2: seq=seq.translate(table)[::-1]
                    q=list('I'*100); q[rng.randrange(100)]='#'
                    if lane==3: q[70:]='#'*30
                    out.write(f'@control.{lane}.{i}/{role}\n{seq}\n+\n{"".join(q)}\n')
    inputs={str(f):digest(f) for f in raw.iterdir()}
    cfg=dict(schema_version='2.0.0',reference=str(ref),sample_id='CONTROL',trimmer='fastp',mapper='minimap2',
             caller='bcftools',metadata={'platform':'Illumina','study_type':'WGS'},save_space=True,bqsr='skip',
             resources={'cpu':6,'max_jobs':1,'max_threads':2,'minimum_free_mb':32})
    path=project/'config.json'; path.write_text(json.dumps(cfg,indent=2))
    print('Control:',project,flush=True)
    with (project/'console.log').open('w') as out:
        subprocess.run(['bash',str(root/'ngsme.sh'),'--full-cycle','--project',project.name,'--config',str(path)],
                       cwd=root,stdin=subprocess.DEVNULL,stdout=out,stderr=subprocess.STDOUT,check=True)
    summary=next(project.glob('runs/*/run_summary.json'))
    result=read_json(summary); assert result['status']=='succeeded'
    bam=Path(result['bam']); raw_bam=Path(result['mapping_bam']); folder=summary.parent
    proof=read_json(raw_bam.parent/'verification.json')
    assert len(proof['groups'])==4 and digest(raw_bam)==proof['sha256']
    assert digest(bam)==read_json(bam.parent/'manifest.json')['files']['final.bam']['sha256']
    selected=[read_json(f) for f in sorted(folder.glob('qc/*/selected.json'))]
    assert [j['trimmed'] for j in selected]==[False,False,False,True]
    assert proof['mapped_only'] and sum(j['read_count'] for j in selected)==proof['input_reads']
    assert 0<proof['primary_mapped']<=min(proof['records'],proof['input_reads'])
    for f in folder.glob('qc/*/baseline/analysis/analysis.json'):
        assert len(read_json(f)['extensions']['ngsme.legacy']['variant_plan']['variants'])==1
    events=[json.loads(line) for line in (folder/'mapping/timeline.jsonl').read_text().splitlines()]
    maps={e['job']:[e['monotonic_ns']] for e in events if e['event']=='mapping.started'}
    for e in events:
        if e['event']=='mapping.verified': maps[e['job']].append(e['monotonic_ns'])
    overlaps=[]
    for s,e in zip([i for i in events if i['event']=='merge.started'],[i for i in events if i['event']=='merge.verified']):
        overlaps.extend(j for j,(start,stop) in maps.items() if j not in s['groups'] and
                        max(start,s['monotonic_ns'])<min(stop,e['monotonic_ns']))
    assert overlaps,'Expected a real mapper and merger to overlap'
    def intervals(pattern,label):
        times=[]
        for path in folder.glob(pattern):
            cmd=next(c for c in read_json(path) if c['label']==label)
            assert all(rc==0 for rc in cmd['exit_codes'])
            times.append((path.parent.name,datetime.fromisoformat(cmd['started_at'].replace('Z','+00:00')),
                          datetime.fromisoformat(cmd['finished_at'].replace('Z','+00:00'))))
        return times
    mapping_times=intervals('mapping/jobs/*/commands.json','Mapping → read group → coordinate sort')
    merging_times=intervals('mapping/merges/*/commands.json','SAMtools merge')
    concurrent=[(m,j) for m,a,b in merging_times for j,c,d in mapping_times if max(a,c)<min(b,d)]
    assert concurrent,'No overlap in actual command journals'
    assert set(folder.glob('mapping/**/*.bam'))=={raw_bam}
    assert all(digest(f)==h for f,h in inputs.items())
    vcf=next(f for f in (Path(result['calling_directory'])/'results').iterdir() if f.name.endswith(('.vcf','.vcf.gz')))
    with (gzip.open if vcf.suffix=='.gz' else open)(vcf,'rt') as f:
        known=any(v[0]=='chr1' and int(v[1])==pos and v[3]==sequence[pos-1] and alt in v[4].split(',')
                  for row in f if not row.startswith('#') for v in [row.split('\t')])
    assert known,'Control SNP missing'
    state=History(project).read(verify=True)[0]
    end=list(state.events.values())[-1]
    assert end['event_type']=='run.finished' and end['payload']['status']=='succeeded' and end['payload']['selected_artifact_ids']
    evidence=dict(project=str(project),bam=str(bam),vcf=str(vcf),records=proof['records'],lanes=4,trimmed_lanes=1,
                  overlap_with_jobs=overlaps,overlapping_commands=concurrent,known_snp=f'chr1:{pos} {sequence[pos-1]}>{alt}',history_events=len(state.events),
                  raw_sha256_preserved=True,intermediate_bams_remaining=0)
    (project/'verification-061.json').write_text(json.dumps(evidence,indent=2)+'\n')
    print(json.dumps(evidence,indent=2))


if __name__=='__main__': main()
