"""Fresh indel-enriched simulation. Coordinate and edit truth never enters the FASTQ."""
import argparse
from collections import Counter
from contextlib import ExitStack
import csv
import hashlib
import itertools
import json
from pathlib import Path
import random
import subprocess

from seqmap_truth import ADAPTER, BASES, COMPLEMENT, READ, alternate, quality_donors, sha

BLOCK = 16384
SEEDS = {'fit': 171392841, 'test': 891423691, 'stress': 511708473}
# SNV rate, probability of an indel per template, fraction of indels of size one,
# sequencer error multiplier, probability of a chimeric R2
SCENARIOS = {'fit': (.001,.36,.92,1,.01), 'test': (.001,.36,.92,1,.01),
             'stress': (.008,.55,.78,2,.06)}


def partition(contig, block):
    token = hashlib.sha256(f'indel1/{contig}/{block}'.encode()).digest()
    bucket = int.from_bytes(token[:4], 'big') % 10
    return 'stress' if bucket == 0 else 'fit' if bucket <= 4 else 'test'


def windows(reference, excluded, split, rng):
    cells = []
    for line in Path(str(reference)+'.fai').read_text().splitlines():
        chrom, size, *_ = line.split('\t')
        size = int(size)
        for left in range(0,size,BLOCK):
            width = min(BLOCK,size-left)
            if width>=1700 and (chrom,left//32768) not in excluded and partition(chrom,left//BLOCK)==split:
                cells.append((chrom,left,width))
    rng.shuffle(cells)
    for chrom,left,width in cells:
        u=rng.random()
        length=(rng.randint(125,249) if u<.02 else rng.randint(1101,1550) if u<.04
                else max(250,min(1100,round(rng.gauss(568,145)))))
        begin=left+rng.randrange(width-length+1)
        yield f'{chrom}:{begin+1}-{begin+length}'


def make_template(dna, start, split, donors, rng):
    snv, rate, single, err, chimeras=SCENARIOS[split]
    hap=[alternate(b,rng) if rng.random()<snv else b for b in dna]
    coords=list(range(start,start+len(dna)))  # 1-based reference positions
    flags=['snv'] if ''.join(hap)!=dna else []
    event=None
    if rng.random()<rate:
        n=1 if rng.random()<single else rng.randint(2,3)
        cut=rng.randint(12,min(READ-12,len(dna)-13))
        if rng.getrandbits(1):
            cut=len(dna)-cut
        if rng.getrandbits(1):
            alt=''.join(rng.choices(BASES,k=n));hap[cut:cut]=alt;coords[cut:cut]=[None]*n
            event=('I',cut,alt)
        else:
            event=('D',cut,dna[cut:cut+n]);del hap[cut:cut+n],coords[cut:cut+n]
        flags.append(event[0]+str(n))
    if len(hap)<READ:flags.append('readthrough')
    reverse_first=bool(rng.getrandbits(1)); ends=[]
    for side,(_,qual,ns) in enumerate(donors):
        reverse=reverse_first ^ bool(side)
        sl=slice(-READ,None) if reverse else slice(0,READ)
        seq=''.join(hap[sl]);positions=[x for x in coords[sl] if x is not None]
        pos=positions[0];edit='M'
        if event:
            op,cut,allele=event
            boundary=start+cut-1   # zero-based space between reference bases
            if pos-1<boundary and boundary+(len(allele) if op=='D' else 0)<positions[-1]:
                left=boundary
                if len(allele)==1:
                    while left>pos-1 and dna[left-start]==allele:
                        left-=1
                edit=f'{op}:{left}:{allele}'
        if reverse:seq=seq.translate(COMPLEMENT)[::-1]
        seq=list((seq+ADAPTER)[:READ])
        for i,q in enumerate(qual):
            if rng.random()<min(.75,err*10**(-(ord(q)-33)/10)):
                seq[i]=alternate(seq[i],rng)
        for i in ns:seq[i]='N'
        if side==1 and rng.random()<chimeras:
            seq[READ//2:]=rng.choices(BASES,k=READ-READ//2);pos=0;edit='unknown';flags.append('chimeric_R2')
        if len(hap)<READ:edit='unknown'
        ends.append((''.join(seq),qual,pos,'-' if reverse else '+',edit))
    return ends,'+'.join(flags) or 'ordinary'


def generate(a):
    a.output.mkdir(parents=True,exist_ok=False)
    if sha(a.reference)!=a.reference_sha256:raise ValueError('Unexpected reference')
    old=json.loads((a.previous_truth/'manifest.json').read_text())
    excluded=set()
    for split in SEEDS:
        file=a.previous_truth/split/'truth.tsv'
        if sha(file)!=old['artifacts'][split+'/truth.tsv']:raise ValueError('Changed earlier coordinates')
        with file.open() as f:
            excluded.update((r['contig'],int(r['block'])) for r in csv.DictReader(f,delimiter='\t'))
    manifest=dict(generator='indel-enriched-v1',reference_sha256=a.reference_sha256,block_size=BLOCK,
                  read_length=READ,seeds=SEEDS,parameters=SCENARIOS,previous_truth_sha256=sha(a.previous_truth/'manifest.json'),
                  excluded_old_blocks=len(excluded),artifacts={},counts={},donors={})
    # Skip the quality profiles consumed in the earlier calibration as well.
    train=itertools.islice(quality_donors(*a.fit_donors),40000,None)
    testing=itertools.islice(quality_donors(*a.test_donors),40000,None)
    with ExitStack() as stack:
        streams={}
        for group in ('fit','holdout'):
            root=a.output/group;root.mkdir()
            streams[group]=[stack.enter_context((root/f'R{i}.fastq').open('w',newline='\n')) for i in (1,2)]
        for split,count in [('fit',a.pairs),('test',a.pairs),('stress',a.stress)]:
            d=a.output/split;d.mkdir(exist_ok=True);rng=random.Random(SEEDS[split])
            region_file=d/'windows.txt';region_file.write_text('\n'.join(windows(a.reference,excluded,split,rng))+'\n')
            with (d/'windows.fa').open('wb') as out:
                subprocess.run([a.samtools,'faidx','-n','4096','-r',region_file,a.reference],stdout=out,check=True)
            stats=Counter();donor_hash=hashlib.sha256();group='fit' if split=='fit' else 'holdout'
            with (d/'windows.fa').open() as seqs,(d/'truth.tsv').open('w',newline='') as out:
                t=csv.writer(out,delimiter='\t',lineterminator='\n')
                t.writerow('name block contig R1_pos R1_strand R2_pos R2_strand scenario eval_end R1_edit R2_edit'.split())
                for header in seqs:
                    dna=next(seqs).strip().upper()
                    if set(dna)-set(BASES):continue
                    chrom,interval=header.strip()[1:].rsplit(':',1);begin,end=map(int,interval.split('-'))
                    if len(dna)!=end-begin+1:raise ValueError('Truncated reference window')
                    donor=next(train if split=='fit' else testing)
                    donor_hash.update(repr(donor).encode())
                    ends,scenario=make_template(dna,begin,split,donor,rng)
                    ordinal=stats['pairs']+1+(a.pairs if split=='stress' else 0);name=f'{group}.{ordinal:07d}'
                    for i,(seq,qual,*_) in enumerate(ends):
                        streams[group][i].write(f'@{name}/{i+1}\n{seq}\n+\n{qual}\n')
                    t.writerow((name,(begin-1)//BLOCK,chrom,*ends[0][2:4],*ends[1][2:4],
                                scenario,rng.randint(1,2),ends[0][4],ends[1][4]))
                    stats[scenario]+=1;stats['pairs']+=1
                    if stats['pairs']==count:break
            if stats['pairs']!=count:raise ValueError(f'Too few fresh blocks for {split}: {stats["pairs"]}')
            manifest['counts'][split]=stats
            manifest['donors'][split]=dict(files=list(map(str,a.fit_donors if split=='fit' else a.test_donors)),
                 first_record0=40000+(a.pairs if split=='stress' else 0),profiles_sha256=donor_hash.hexdigest())
            manifest['artifacts'][split+'/truth.tsv']=sha(d/'truth.tsv')
    for group in ('fit','holdout'):
        for i in (1,2):
            rel=f'{group}/R{i}.fastq';manifest['artifacts'][rel]=sha(a.output/rel)
    (a.output/'manifest.json').write_text(json.dumps(manifest,sort_keys=True,indent=2)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('reference','previous-truth','samtools','output'):p.add_argument('--'+k,type=Path,required=True)
    for k in ('fit-donors','test-donors'):p.add_argument('--'+k,nargs=2,type=Path,required=True)
    p.add_argument('--reference-sha256',required=True)
    p.add_argument('--pairs',type=int,default=24000);p.add_argument('--stress',type=int,default=6000)
    generate(p.parse_args())
