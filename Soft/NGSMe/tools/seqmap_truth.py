"""Generate blinded paired FASTQ and separate origin tables for GRCh38 MAPQ tests.

Sequence is extracted by samtools faidx. Only quality strings and N masks
are used from the donor FASTQs. No aligner is consulted to assign truth.
"""
import argparse
from collections import Counter
from contextlib import ExitStack
import csv
import gzip
import hashlib
import json
from pathlib import Path
import random
import subprocess

READ = 148
BLOCK = 32768
SEEDS = {'fit': 6719423, 'test': 8494271, 'stress': 5770139}
SCENARIOS = {'fit': (0.001, 0.06, 1.0), 'test': (0.001, 0.06, 1.0), 'stress': (0.008, 0.35, 2.0)}
COMPLEMENT = str.maketrans('ACGTN', 'TGCAN')
ADAPTER = 'AGATCGGAAGAGCACACGTCTGAACTCCAGTCA'
BASES = 'ACGT'


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1024*1024), b''):
            h.update(block)
    return h.hexdigest()


def partition(contig, block):
    v = int.from_bytes(hashlib.sha256(f'{contig}/{block}'.encode()).digest()[:4], 'big') % 10
    return 'stress' if v == 0 else 'fit' if v <= 4 else 'test'


def quality_donors(r1, r2):
    with gzip.open(r1, 'rt', encoding='ascii') as f, gzip.open(r2, 'rt', encoding='ascii') as g:
        while True:
            pair = []
            for stream in (f, g):
                header = stream.readline().strip()
                if not header:
                    raise ValueError('Not enough donor pairs')
                seq, plus, qual = (stream.readline().strip() for _ in range(3))
                if not header.startswith('@') or not plus.startswith('+') or len(seq) != READ or len(qual) != READ:
                    raise ValueError('Expected intact 2x148 donor reads')
                pair.append((header.split()[0], qual, [i for i,c in enumerate(seq) if c == 'N']))
            if pair[0][0].removesuffix('/1') != pair[1][0].removesuffix('/2'):
                raise ValueError('Unpaired quality donors')
            yield pair


def choose_windows(fai, split, requested, rng):
    cells = []
    for line in fai.read_text().splitlines():
        contig, length, *_ = line.split('\t')
        for start in range(0, int(length), BLOCK):
            width = min(BLOCK, int(length)-start)
            if width >= 1700 and partition(contig,start//BLOCK) == split:
                cells.append((contig,start,width))
    rng.shuffle(cells)
    for contig,block,width in cells[:min(len(cells), int(1.45*requested)+100)]:
        u = rng.random()
        size = (rng.randint(125,249) if u < .02 else rng.randint(1101,1550) if u < .04
                else max(250,min(1100,round(rng.gauss(568,145)))))
        start = block + rng.randint(0,width-size)
        yield f'{contig}:{start+1}-{start+size}'


def alternate(base, rng):
    return rng.choice(BASES.replace(base,''))


def make_pair(dna, start, split, donors, rng):
    snv_rate, indel_rate, error_scale = SCENARIOS[split]
    hap = [alternate(base,rng) if rng.random() < snv_rate else base for base in dna]
    coordinates = list(range(start, start+len(dna)))  # 1-based reference positions
    flags = ['snv'] if ''.join(hap) != dna else []
    if rng.random() < indel_rate:
        length = rng.randint(1,3)
        i = rng.randint(4, min(READ-4,len(dna)-5))
        if rng.getrandbits(1):
            i = len(dna)-i
        if rng.getrandbits(1):
            hap[i:i] = rng.choices(BASES,k=length)
            coordinates[i:i] = [None]*length
            flags.append('insertion')
        else:
            del hap[i:i+length], coordinates[i:i+length]
            flags.append('deletion')
    if len(hap)<READ:
        flags.append('readthrough')
    ends = []
    normal = bool(rng.getrandbits(1))
    for side,(_, qual, ns) in enumerate(donors):
        reverse = normal == bool(side)
        seq = ''.join(hap[-READ:] if reverse else hap[:READ])
        pos = min(x for x in (coordinates[-READ:] if reverse else coordinates[:READ]) if x is not None)
        if reverse:
            seq = seq.translate(COMPLEMENT)[::-1]
        seq = list((seq+ADAPTER)[:READ])
        for i,q in enumerate(qual):
            if rng.random()<min(.75,error_scale * 10**(-(ord(q)-33)/10)):
                seq[i] = alternate(seq[i], rng)
        for i in ns:
            seq[i] = 'N'
        if side == 1 and rng.random() < (.06 if split=='stress' else .01):
            # A tail joined to unrelated sequence has no valid full-length origin.
            seq[READ//2:] = rng.choices(BASES,k=READ-READ//2)
            pos=0
            flags.append('chimeric_R2')
        ends.append((''.join(seq),qual,pos,'-' if reverse else '+'))
    return ends, '+'.join(flags) or 'ordinary'


def generate(args):
    args.output.mkdir(parents=True,exist_ok=False)
    profile = {'generator':'human-fragment-v1','read_length':READ,'block_size':BLOCK,
               'reference_sha256':sha(args.reference),'mapper_reference':'complete unchanged FASTA',
               'parameters':SCENARIOS,'seeds':SEEDS,'counts':{},'artifacts':{},'donors':{}}
    if profile['reference_sha256'] != args.reference_sha256:
        raise ValueError('Reference SHA256 differs from experiment specification')
    train_donors=quality_donors(*args.fit_donors)
    valid_donors=quality_donors(*args.test_donors)
    with ExitStack() as stack:
        streams = {}
        for group in ('fit','holdout'):
            d=args.output/group
            d.mkdir()
            streams[group]=[stack.enter_context((d/f'R{role}.fastq').open('w',encoding='ascii',newline='\n')) for role in (1,2)]
        for split,requested in [('fit',args.pairs),('test',args.pairs),('stress',args.stress)]:
            rng=random.Random(SEEDS[split])
            d=args.output/split
            d.mkdir(exist_ok=True)
            windows=d/'windows.txt'
            windows.write_text('\n'.join(choose_windows(Path(str(args.reference)+'.fai'),split,requested,rng))+'\n')
            seqfile=d/'windows.fa'
            cmd=[str(args.samtools),'faidx','-n','4096','-r',str(windows),str(args.reference)]
            with seqfile.open('wb') as out:
                subprocess.run(cmd,stdout=out,check=True)
            (d/'extract.json').write_text(json.dumps(cmd,indent=2))
            stats=Counter(); profiles=hashlib.sha256()
            group='fit' if split=='fit' else 'holdout'
            with seqfile.open() as fragments, (d/'truth.tsv').open('w',newline='') as file:
                writer=csv.writer(file,delimiter='\t',lineterminator='\n')
                writer.writerow(('name','block','contig','R1_pos','R1_strand','R2_pos','R2_strand','scenario','eval_end'))
                for header in fragments:
                    dna=next(fragments).strip().upper()
                    if set(dna)-set(BASES):
                        continue
                    contig,interval=header.strip()[1:].rsplit(':',1)
                    start,end=map(int,interval.split('-'))
                    if len(dna)!=end-start+1:
                        raise ValueError('Truncated samtools interval')
                    donor=next(train_donors if split=='fit' else valid_donors)
                    for tag,qual,ns in donor:
                        profiles.update(f'{tag}\t{qual}\t{ns}\n'.encode())
                    ends,scenario=make_pair(dna,start,split,donor,rng)
                    ordinal=stats['pairs']+1+(args.pairs if split=='stress' else 0)
                    name=f'{group}.{ordinal:07d}'
                    for role,(seq,qual,_,strand) in enumerate(ends,1):
                        streams[group][role-1].write(f'@{name}/{role}\n{seq}\n+\n{qual}\n')
                    writer.writerow((name,(start-1)//BLOCK,contig,*ends[0][2:],*ends[1][2:],scenario,rng.randint(1,2)))
                    stats['pairs']+=1;stats[scenario]+=1
                    if stats['pairs']==requested:
                        break
            if stats['pairs']!=requested:
                raise ValueError(f'Too few unambiguous fragments in {split}: {stats["pairs"]}')
            profile['counts'][split]=dict(stats)
            profile['donors'][split]={'files':list(map(str,args.fit_donors if split=='fit' else args.test_donors)),
                                      'consumed_names_qualities_and_N_masks_sha256':profiles.hexdigest()}
            profile['artifacts'][split+'/truth.tsv']=sha(d/'truth.tsv')
    for group in ('fit','holdout'):
        for role in ('R1','R2'):
            rel=f'{group}/{role}.fastq';profile['artifacts'][rel]=sha(args.output/rel)
    (args.output/'manifest.json').write_text(json.dumps(profile,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('reference','samtools','output'):
        p.add_argument('--'+k,type=Path,required=True)
    p.add_argument('--reference-sha256',required=True)
    for k in ('fit-donors','test-donors'):
        p.add_argument('--'+k,nargs=2,type=Path,required=True)
    p.add_argument('--pairs',type=int,default=24000)
    p.add_argument('--stress',type=int,default=6000)
    generate(p.parse_args())
