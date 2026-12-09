"""Native compact-mode integration on 120 pairs with known edits on both strands."""
import argparse
import json
from pathlib import Path
import random
import subprocess
import sys

from ngsme_history.seqmap_bam import rc


def validate(a):
    a.output=a.output.resolve();a.output.mkdir(parents=True,exist_ok=False)
    rng=random.Random(20261120)
    ref=''.join(rng.choices('ACGT',k=125000));reference=a.output/'ref.fa'
    reference.write_text('>chrControl known fragment\n'+ref+'\n')
    truth={}
    with (a.output/'1.fq').open('w') as r1,(a.output/'2.fq').open('w') as r2:
        for i in range(120):
            first_reverse=i%2==1
            for side,stream in enumerate((r1,r2),1):
                reverse=first_reverse^(side==2)
                start=i*1000+(560 if reverse else 100)
                kind=('M','I','D')[(i+side)%3]
                span={'M':148,'I':147,'D':149}[kind]
                template=ref[start:start+span];seq=template
                cut=next(k for k in range(68,86) if template[k-1]!=template[k]!=template[k+1])
                cigar='148M'
                if kind=='I':
                    ins=next(b for b in 'ACGT' if b not in template[cut-1:cut+1])
                    seq=template[:cut]+ins+template[cut:]
                    cigar=f'{cut}M1I{147-cut}M'
                if kind=='D':
                    seq=template[:cut]+template[cut+1:]
                    cigar=f'{cut}M1D{148-cut}M'
                snv=i%4==0
                if snv:
                    seq=seq[:95]+next(b for b in 'ACGT' if b!=seq[95])+seq[96:]
                qual=''.join(chr(35+rng.randrange(1,38)) for _ in range(148))
                original=rc(seq) if reverse else seq
                key=f'control.{i}/{side}'
                stream.write(f'@{key}\n{original}\n+\n{qual}\n')
                truth[key]=dict(cigar=cigar,pos=start+1,reverse=reverse,nm=int(kind!='M')+snv,
                                seq=seq,qual=qual[::-1] if reverse else qual,span=span,kind=kind)
    base=[sys.executable,'-m','ngsme_history.seqmap_bam','--r1',a.output/'1.fq','--r2',a.output/'2.fq',
          '--reference',reference,'--max-pairs','120','--sample-id','control','--library-id','lib',
          '--mismatches','2','--indels','1','--seqmap',a.seqmap,'--samtools',a.samtools,
          '--seqmap-memory-mb','128','--processes','2']
    def run(cmd,log):
        with (a.output/(log+'.log')).open('wb') as f:
            subprocess.run(list(map(str,cmd)),stdout=f,stderr=subprocess.STDOUT,check=True)
    for name in ('direct','two-stage'):
        d=a.output/name
        run([*base,'--output-dir',d]+(['--native-only'] if name=='two-stage' else []),name)
        if name=='two-stage':
            finish=[sys.executable,'-m','ngsme_history.seqmap_bam','finish','--run',d,'--samtools',a.samtools]
            compact=d/'R2.eland'
            original=compact.read_bytes()
            compact.write_bytes(original+b'corrupted\n')
            try:
                rejected=subprocess.run(finish,capture_output=True,text=True)
                assert rejected.returncode==2 and 'ELAND2' in rejected.stderr
                assert not (d/'alignments.bam').exists()
                assert json.loads((d/'report.json').read_text())['status']=='native_ready'
            finally:
                compact.write_bytes(original)
            run(finish,'finish')
        commands=json.loads((d/'commands.json').read_text())
        assert all('/output_all_matches' not in c['argv'] for c in commands)
        assert all(len((d/f'R{i}.eland').read_text().splitlines())==120 for i in (1,2))
        records=subprocess.check_output([a.samtools,'view',d/'alignments.bam'],text=True).splitlines()
        assert len(records)==240
        observed={}
        for line in records:
            f=line.split('\t');tags={t[:2]:t.split(':',2)[2] for t in f[11:]}
            key=tags['zq'];t=truth[key];mate=truth[key[:-1]+('2' if key[-1]=='1' else '1')]
            flag=int(f[1]);assert not flag&4 and flag&2,(key,tags['zr'])
            assert (f[5],int(f[3]),flag&16!=0,int(tags['NM']),f[9],f[10])==(
                t['cigar'],t['pos'],t['reverse'],t['nm'],t['seq'],t['qual']),(key,t,f)
            span=max(t['pos']+t['span'],mate['pos']+mate['span'])-min(t['pos'],mate['pos'])
            assert (tags['MC'],int(f[7]),int(f[8]))==(mate['cigar'],mate['pos'],(-span if t['reverse'] else span))
            assert key not in observed;observed[key]=line
        if name=='direct':first=observed
        else:assert observed==first
        with (d/'calmd.log').open('wb') as errors:
            subprocess.run([a.samtools,'calmd','-b',d/'alignments.bam',d/'inputs/reference.fa'],
                           stdout=subprocess.DEVNULL,stderr=errors,check=True)
        assert not (d/'calmd.log').read_bytes()
    rebuilt=a.output/'reused'
    run([sys.executable,'-m','ngsme_history.seqmap_bam','reuse-native','--run',a.output/'direct',
         '--output-dir',rebuilt,'--samtools',a.samtools],'reuse')
    rebuilt_records=subprocess.check_output([a.samtools,'view',rebuilt/'alignments.bam'],text=True).splitlines()
    assert sorted(rebuilt_records)==sorted(first.values())
    assert json.loads((rebuilt/'report.json').read_text())['reused_native_from']['run']==str(a.output/'direct')
    summary=dict(pairs=120,verified_records=240,identical_direct_and_two_stage=True,calmd_differences=0,
                 changed_eland_rejected_and_recovered=True,identical_reused_records=True,
                 by_kind={k:sum(x['kind']==k for x in truth.values()) for k in ('M','I','D')})
    (a.output/'verified.json').write_text(json.dumps(summary,indent=2));print(summary)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for arg in ('samtools','seqmap','output'):p.add_argument('--'+arg,required=True,type=Path)
    validate(p.parse_args())
