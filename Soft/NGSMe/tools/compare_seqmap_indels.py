"""Compare two SeqMap modes on the same HG001 FASTQ and audit the paired BAM."""
import argparse
from collections import Counter
import csv
import gzip
import json
from pathlib import Path
import re
import subprocess

from compare_paired_bams import original_reads, read_bam, classify, template_name
from ngsme_history.io import digest, encoded
from ngsme_history.seqmap_bam import Reference, rc
from ngsme_history.validation import require

CIGAR=re.compile(r'(\d+)([MIDNSHP=X])')


def span(cigar):
    return sum(int(n) for n,op in CIGAR.findall(cigar) if op in 'MDN=X')


def gap_event(record,original,ref):
    if not record.mapped or not ('I' in record.cigar or 'D' in record.cigar):
        return None
    seq=rc(original.sequence) if record.reverse else original.sequence
    r=record.pos-1;q=0;event=None
    for n,op in CIGAR.findall(record.cigar):
        n=int(n)
        if op in 'ID':
            if n!=1 or event is not None:
                return None
            allele=seq[q] if op=='I' else ref.fetch(record.contig,r,1)
            left=r
            while left>0 and ref.fetch(record.contig,left-1,1)==allele:
                left-=1
            event=(record.contig,op,left,allele)
        if op in 'MDN=X':r+=n
        if op in 'M=XIS':q+=n
    return event


def verify_mates(samtools,bam,records):
    checked=0
    with subprocess.Popen([samtools,'view',bam],stdout=subprocess.PIPE,text=True) as p:
        for line in p.stdout:
            f=line.rstrip('\n').split('\t'); tags={t[:2]:t.split(':',2)[2] for t in f[11:]}
            role=1 if int(f[1])&64 else 2;name=template_name(tags['zq'],role)
            a,b=records[name,role],records[name,3-role]
            require(tags.get('MQ')==(str(b.mapq) if b.mapped else None),'Некорректный MQ')
            require(tags.get('MC')==(b.cigar if a.mapped or b.mapped else None),'Некорректный MC')
            if a.mapped and b.mapped and a.contig==b.contig:
                a_end=a.pos+span(a.cigar);b_end=b.pos+span(b.cigar)
                size=max(a_end,b_end)-min(a.pos,b.pos)
                require(abs(a.tlen)==size and a.tlen==-b.tlen,'TLEN отличается от длины по референсу')
                if a.pos!=b.pos:
                    require((a.tlen>0)==(a.pos<b.pos),'Некорректный знак TLEN')
            else:
                require(a.tlen==0,'Ненулевой TLEN без общего референса')
            checked+=1
        require(p.wait()==0,'samtools view')
    return checked


def analyze(a):
    a.output.mkdir(parents=True,exist_ok=False)
    reads=original_reads(a.r1,a.r2)
    old,oldstats,oldsq=read_bam(a.samtools,a.old,reads,True)
    new,newstats,newsq=read_bam(a.samtools,a.new,reads,True)
    other,_,osq=read_bam(a.samtools,a.other,reads,False)
    require(len(reads)==len(old)==len(new)==len(other)==20000,'Неполная выборка HG001')
    require(oldsq==newsq==osq and not oldstats['integrity_discrepancies'] and not newstats['integrity_discrepancies'],
            'Изменилась структура BAM или исходные прочтения')
    ref=Reference(a.reference)
    changes=Counter();reasons=Counter();quality=Counter();gapstats=Counter();candidates=Counter();real_q=Counter()
    with gzip.open(a.output/'reads.tsv.gz','wt',newline='') as out:
        writer=csv.writer(out,delimiter='\t',lineterminator='\n')
        writer.writerow('ordinal name role transition old_reason old_pos old_cigar old_mapq new_reason new_contig new_pos new_cigar new_mapq nextgenmap_agreement new_event0 nextgenmap_event0'.split())
        for key,source in reads.items():
            before,after,alt=old[key],new[key],other[key]
            change=classify(before,after)
            transition={'seqmap_only':'lost','other_only':'gained','both_unmapped':'unmapped_both',
                        'same_position_and_strand':'retained_same_location'}.get(change,'retained_different_location')
            changes[transition]+=1;reasons[f'{before.reason} -> {after.reason}']+=1
            quality[f'{int(before.mapped and before.mapq>=20)} -> {int(after.mapped and after.mapq>=20)}']+=1
            cmp=classify(after,alt);new_event=gap_event(after,source,ref);other_event=gap_event(alt,source,ref)
            if after.mapped:real_q[f'Q{after.mapq}/{cmp}']+=1
            if new_event:
                op=new_event[1]
                gapstats[op]+=1;gapstats['Q20_'+op]+=after.mapq>=20
                gapstats['gained_'+op]+=transition=='gained'
                gapstats['same_normalized_allele_'+op]+=new_event==other_event and after.reverse==alt.reverse
            if not before.mapped and other_event and alt.nm is not None and alt.nm<=2 and \
                    all(op in 'MID=X' for n,op in CIGAR.findall(alt.cigar)):
                candidates['total']+=1;candidates['now_mapped']+=after.mapped
                candidates['same_location']+=cmp=='same_position_and_strand'
                candidates['same_normalized_allele']+=new_event==other_event and after.reverse==alt.reverse
                candidates['mapped_ge20']+=after.mapped and after.mapq>=20
            def token(event):return '|'.join(map(str,event)) if event else '.'
            writer.writerow((source.ordinal,*key,transition,before.reason,before.pos,before.cigar,before.mapq,
                             after.reason,after.contig,after.pos,after.cigar,after.mapq,cmp,token(new_event),token(other_event)))
    ref.close()
    checked=verify_mates(a.samtools,a.new,new)
    with (a.output/'calmd.log').open('wb') as log:
        subprocess.run([a.samtools,'calmd','--no-PG','-b',a.new,a.reference],stdout=subprocess.DEVNULL,stderr=log,check=True)
    require(not (a.output/'calmd.log').read_bytes(),'samtools calmd сообщил о расхождениях NM/MD')
    with (a.output/'idxstats.tsv').open('w') as output:
        subprocess.run([a.samtools,'idxstats',a.new],stdout=output,check=True)
    totals=[sum(map(int,l.split('\t')[2:4])) for l in (a.output/'idxstats.tsv').read_text().splitlines()]
    require(sum(totals)==checked==len(reads),'BAI содержит другое число записей')
    result=dict(old=oldstats,new=newstats,transitions=changes,reason_transitions=reasons,passing20_transitions=quality,
                reported_one_base_edits=gapstats,previous_nextgenmap_candidates=candidates,agreement_by_new_q=real_q,
                checked_mate_tags_tlen=checked,samtools_calmd_differences=0,
                hashes={k:digest(getattr(a,k)) for k in ('old','new','other','r1','r2')},
                interpretation='NextGenMap concordance on real HG001 measures agreement; positions and alleles have no per-read truth.')
    (a.output/'comparison.json').write_bytes(encoded(result,True))
    print(json.dumps(dict(transitions=changes,gaps=gapstats,candidates=candidates)))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('old','new','other','samtools','r1','r2','reference','output'):p.add_argument('--'+name,type=Path,required=True)
    analyze(p.parse_args())
