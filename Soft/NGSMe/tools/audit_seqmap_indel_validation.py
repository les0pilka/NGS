"""Independent read-end, allele and confidence-bound audit of a finished indel study."""
import argparse
from collections import Counter
import csv
from decimal import Decimal, localcontext
import json
import math
from pathlib import Path
import re
import subprocess
import tempfile


def selected_bin(pair,role):
    ends=list(pair.values())
    if any(f['flag']&(4|512|1024) or f['size']!=148 or f['mean_q']<20 for f in ends):return
    forward=[f for f in ends if not f['flag']&16]; reverse=[f for f in ends if f['flag']&16]
    if len(forward)!=1 or forward[0]['pos']>reverse[0]['pos']:return
    chrom=ends[0]['chrom']
    if chrom!=ends[1]['chrom'] or not re.fullmatch(r'NC_\d{6}\.\d+',chrom) or not 1<=int(chrom[3:9])<=24:return
    fragment=max(f['pos']+f['span'] for f in ends)-min(f['pos'] for f in ends)
    if not 200<=fragment<=1100:return
    if any(f['extra'] for f in ends):return 'competing'
    mate=pair[role]
    return {'I':'insertion','D':'deletion'}.get(mate['op'],'clean_'+str(mate['nm']))


def inspect_study(a):
    w=a.work;cert=json.loads((w/'heldout/certificate.json').read_text())
    fit=cert['fit'];scores=fit['scores']
    family_alpha=Decimal(str(json.loads((w/'preregistered.json').read_text())['protocol']['family_alpha']))
    previous=set()
    for d in ('fit','test','stress'):
        with (a.previous_truth/d/'truth.tsv').open() as f:
            previous.update((r['contig'],int(r['block'])) for r in csv.DictReader(f,delimiter='\t'))
    seen=set();results={};alleles={}
    for run,splits in [('fit',('fit',)),('holdout',('test','stress'))]:
        labels={};pairs={};requests={}
        for split in splits:
            results[split]={'groups':{g:[0,0] for g in scores},'q20':[0,0],'pairs':0}
            alleles[split]=Counter()
            with (w/'truth'/split/'truth.tsv').open() as f:
                for row in csv.DictReader(f,delimiter='\t'):
                    name=row['name'];block=int(row['block']);chrom=row['contig']
                    if name in labels or (chrom,block) in seen or (chrom,block//2) in previous:
                        raise ValueError('Control fragments overlap')
                    seen.add((chrom,block));labels[name]=(split,row)
        with subprocess.Popen([a.samtools,'view',w/('native-'+run)/'alignments.bam'],stdout=subprocess.PIPE,text=True) as p:
            for line in p.stdout:
                f=line.rstrip('\n').split('\t');flag=int(f[1])
                tags={v[:2]:v.split(':',2)[2] for v in f[11:]}
                name,role_text=tags['zq'].rsplit('/',1);role=int(role_text)
                if flag&(256|2048) or role!=(1 if flag&64 else 2):raise ValueError('Nonprimary end')
                split,row=labels[name]
                ops=re.findall(r'(\d+)([MID])',f[5])
                size=sum(int(n) for n,op in ops if op!='D');span=sum(int(n) for n,op in ops if op!='I')
                gaps=[(int(n),op) for n,op in ops if op!='M']; op=gaps[0][1] if gaps else 'M'
                if gaps and (len(gaps)!=1 or gaps[0][0]!=1 or len(ops)!=3):raise ValueError('Unsupported CIGAR')
                rec=dict(flag=flag,pos=int(f[3]),chrom=f[2],op=op,size=size,span=span,nm=int(tags.get('NM',-1)),
                         extra=sum(map(int,tags['zc'].split(',')[1:]))>1,mean_q=sum(ord(x)-33 for x in f[10])/148)
                correct=(not flag&4 and row['contig']==f[2] and int(row[f'R{role}_pos'])==rec['pos']
                         and row[f'R{role}_strand']==('-' if flag&16 else '+'))
                rec['correct']=correct
                actual=row[f'R{role}_edit']
                if actual not in ('unknown','M') and len(actual.split(':')[2])==1:alleles[split]['true_'+actual[0]]+=1
                if gaps:
                    cnt=alleles[split];cnt['reported_'+op]+=1
                    if not correct:cnt['wrong_origin_'+op]+=1
                    elif actual=='unknown':cnt['unknown_event_'+op]+=1
                    elif actual=='M' or actual[0]!=op or len(actual.split(':')[2])!=1:cnt['different_event_'+op]+=1
                    else:
                        # Compare resulting reference haplotypes, without left-normalizing either event.
                        region=f'{f[2]}:{rec["pos"]}-{rec["pos"]+span-1}'
                        gap_at=int(ops[0][0]);ins_base=f[9][gap_at] if op=='I' else None
                        requests.setdefault(region,[]).append((split,rec['pos']-1,op,gap_at,ins_base,actual))
                pair=pairs.setdefault(name,{})
                if role in pair:raise ValueError('Duplicate end')
                pair[role]=rec
                if len(pair)!=2:continue
                del pairs[name],labels[name]
                stats=results[split];stats['pairs']+=1;chosen=int(row['eval_end']);key=selected_bin(pair,chosen)
                if key:
                    wrong=not pair[chosen]['correct'];bucket=stats['groups'][key];bucket[0]+=1;bucket[1]+=wrong
                    if scores[key]>=20:stats['q20'][0]+=1;stats['q20'][1]+=wrong
            if p.wait():raise RuntimeError('samtools view')
        if pairs or labels:raise ValueError('Missing templates')
        with tempfile.TemporaryDirectory(dir=w) as temp:
            temp=Path(temp);regions=temp/'regions.txt';regions.write_text('\n'.join(requests)+'\n')
            if requests:
                seqs=subprocess.check_output([a.samtools,'faidx','-n','4096','-r',regions,w/('native-'+run)/'inputs/reference.fa'],text=True).splitlines()
                if len(seqs)!=2*len(requests):raise ValueError('Incomplete reference intervals')
                for header,dna in zip(seqs[::2],seqs[1::2]):
                    dna=dna.upper()
                    for split,start,op,k,insert,actual in requests[header[1:]]:
                        _,g,allele=actual.split(':');j=int(g)-start
                        if op=='I':
                            match=dna[:k]+insert+dna[k:]==dna[:j]+allele+dna[j:]
                        else:
                            match=(dna[j]==allele and dna[:k]+dna[k+1:]==dna[:j]+dna[j+1:])
                        alleles[split][('correct_normalized_' if match else 'different_event_')+op]+=1
    if results['fit']['groups']!=fit['counts'] or results['test']['groups']!=cert['test_counts'] or results['stress']['q20']!=cert['stress_q20_counts']:
        raise ValueError('Independent MAPQ counts disagree')
    for split in results:
        path=w/('fitted' if split=='fit' else 'heldout')/'observations.json'
        recorded=json.loads(path.read_text())[split]['edit_truth']
        if Counter({k:v for k,v in recorded.items() if '_q20_' not in k})!=alleles[split]:
            raise ValueError(f'Independent allele counts disagree in {split}')
    with localcontext() as ctx:
        ctx.prec=50
        for key,g in cert['gates'].items():
            n,e=g['n'],g['errors'];p=Decimal(str(g['upper']))
            if e==n:continue
            cdf=sum(Decimal(math.comb(n,i))*p**i*(1-p)**(n-i) for i in range(e+1))
            alpha=family_alpha if key=='stress_q20' else family_alpha/len(scores)
            if abs(cdf-alpha)>Decimal('0.00000001'):raise ValueError('Independent confidence bound differs')
    proof=dict(new_disjoint_blocks=len(seen),excluded_old_blocks=len(previous),statistical_counts=results,
               independent_haplotype_counts=alleles,exact_binomial_bounds_checked=True)
    a.output.write_text(json.dumps(proof,indent=2));print(len(seen),'disjoint fragments verified')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for key in ('work','previous-truth','samtools','output'):p.add_argument('--'+key,type=Path,required=True)
    inspect_study(p.parse_args())
