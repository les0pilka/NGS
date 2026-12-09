"""Compare primary BAM records by original FASTQ template name and read end.

Designed for a bounded cross-mapper validation sample. One mapper supplies
the NGSMe provenance tags, the other retains the original QNAME. A mapped
record agrees in position when its contig, 1-based leftmost aligned position
and strand all match. MAPQ 255 is treated as unavailable.
"""
from __future__ import annotations

import argparse
from collections import Counter
from dataclasses import dataclass
import gzip
import hashlib
from itertools import zip_longest
import json
from pathlib import Path
import subprocess


@dataclass
class Original:
    ordinal: int
    header: str
    sequence: str
    quality: str


def template_name(name, role):
    return name[:-2] if name.endswith('/'+str(role)) else name


def original_reads(r1, r2):
    def read_records(path):
        with (gzip.open if path.suffix == '.gz' else open)(path,'rt',encoding='ascii') as stream:
            for header in stream:
                seq, plus, qual = (stream.readline().rstrip('\r\n') for _ in range(3))
                if not header.startswith('@') or not plus.startswith('+') or not seq or len(seq) != len(qual):
                    raise ValueError(f'Invalid FASTQ record in {path}')
                yield header[1:].rstrip('\r\n'), seq, qual
    originals = {}
    for ordinal, pair in enumerate(zip_longest(read_records(r1),read_records(r2)),1):
        if None in pair:
            raise ValueError('Different numbers of records in R1 and R2')
        keys = [template_name(read[0].split()[0],end) for end,read in enumerate(pair,1)]
        if keys[0] != keys[1] or (keys[0],1) in originals:
            raise ValueError('Cannot join this sample by original template name and end')
        for end, read in enumerate(pair,1):
            originals[keys[0],end] = Original(ordinal,*read)
    return originals


@dataclass
class Alignment:
    qname: str
    flag: int
    contig: str
    pos: int
    cigar: str
    mapq: int
    mate_contig: str
    mate_pos: int
    tlen: int
    nm: int | None
    reason: str

    @property
    def mapped(self):
        return not self.flag & 4

    @property
    def reverse(self):
        return bool(self.flag & 16)

def read_bam(samtools, path, originals, provenance):
    records = {}
    metrics, counts, quality = Counter(), Counter(), Counter()
    problems = Counter()
    dictionary, groups = {}, {}
    contig_order = {}
    previous = (-1,0)
    flip = str.maketrans('ACGTN','TGCAN')
    with subprocess.Popen([samtools,'view','-h',path],stdout=subprocess.PIPE,text=True) as proc:
        for line in proc.stdout:
            f = line.rstrip('\n').split('\t')
            if f[0].startswith('@'):
                if f[0] in ('@SQ','@RG'):
                    header = dict(tag.split(':',1) for tag in f[1:])
                    if f[0]=='@SQ':
                        name = header['SN']
                        if name in dictionary:
                            raise ValueError('Duplicate @SQ name')
                        contig_order[name] = len(dictionary)
                        dictionary[name] = int(header['LN'])
                    else:
                        groups[header['ID']] = header.get('SM')
                continue
            flag = int(f[1])
            current = (contig_order[f[2]],int(f[3])) if f[2]!='*' else (len(dictionary),0)
            if current < previous:
                problems['coordinate_sort'] += 1
            previous = current
            metrics['all_records'] += 1
            if flag & (256|2048):
                metrics['secondary'] += bool(flag & 256)
                metrics['supplementary'] += bool(flag & 2048)
                continue
            metrics['primary'] += 1
            if not flag & 1 or bool(flag & 64)==bool(flag & 128):
                raise ValueError(f'Invalid primary mate flags for {f[0]}')
            role = 1 if flag & 64 else 2
            tags = {tag[:2]:tag.split(':',2)[2] for tag in f[11:]}
            name = tags['zq'] if provenance else f[0]
            key = (template_name(name,role),role)
            if key in records or key not in originals:
                raise ValueError(f'Duplicate or unknown primary mate {key}')
            original = originals[key]
            if provenance and (int(tags['zo']) != original.ordinal or tags['zh'] != original.header):
                problems['original_header_or_ordinal'] += 1
            seq = f[9].translate(flip)[::-1] if flag & 16 else f[9]
            quality_string = f[10][::-1] if flag & 16 else f[10]
            if seq != original.sequence:
                problems['sequence_round_trip'] += 1
            if quality_string != original.quality:
                problems['quality_round_trip'] += 1
            if groups.get(tags.get('RG')) != 'HG001':
                problems['sample_or_read_group'] += 1
            record = Alignment(f[0],flag,f[2],int(f[3]),f[5],int(f[4]),f[2] if f[6]=='=' else f[6],
                               int(f[7]),int(f[8]),int(tags['NM']) if 'NM' in tags else None,tags.get('zr',''))
            records[key] = record
            counts[f'R{role}_mapped'] += record.mapped
            counts['proper_pair_records'] += bool(flag & 2)
            if record.mapped:
                quality[record.mapq] += 1
                counts['mapped_with_soft_clip'] += 'S' in record.cigar
                counts['mapped_with_indel'] += 'I' in record.cigar or 'D' in record.cigar
                counts['mapped_mapq_20_to_254'] += 20 <= record.mapq < 255
                counts['mapped_mapq_255_unknown'] += record.mapq == 255
        if proc.wait():
            raise ValueError(f'samtools could not fully decode {path}')
    # SAM permits placement of an unmapped mate at its mapped partner's
    # coordinate. Verify reciprocal positions for pairs where both have a match.
    for name, role in originals:
        if role != 1:
            continue
        first, second = records.get((name,1)), records.get((name,2))
        if first is None or second is None:
            continue
        if first.qname != second.qname:
            problems['different_qname_in_template'] += 1
        for a,b in ((first,second),(second,first)):
            if bool(a.flag & 8) == b.mapped or (b.mapped and bool(a.flag & 32) != b.reverse):
                problems['mate_flags'] += 1
            if a.mapped and b.mapped and (a.mate_contig,a.mate_pos)!=(b.contig,b.pos):
                problems['mate_coordinates'] += 1
        if first.mapped and second.mapped and first.contig==second.contig and first.tlen != -second.tlen:
            problems['nonreciprocal_tlen'] += 1
        counts['templates_both_mapped'] += first.mapped and second.mapped
        counts['templates_proper_pair'] += bool(first.flag & 2 and second.flag & 2)
    counters = dict(**metrics,**counts,missing_primary=len(originals)-len(records),
                    mapped_mapq_histogram=dict(sorted(quality.items())),read_groups=groups,
                    integrity_discrepancies=dict(problems))
    return records, counters, dictionary


def classify(a,b):
    if a is None or b is None:
        return 'missing_primary'
    if not a.mapped or not b.mapped:
        if a.mapped: return 'seqmap_only'
        if b.mapped: return 'other_only'
        return 'both_unmapped'
    if a.contig!=b.contig: return 'different_contig'
    if a.reverse!=b.reverse: return 'different_strand_same_contig'
    if a.pos!=b.pos: return 'different_pos_same_contig_and_strand'
    return 'same_position_and_strand'


def compare(originals, seq, other, tsv):
    cases = {role:Counter() for role in ('all','R1','R2')}
    exact, explanations, pair_cases, reasons, same_mapq = Counter(), Counter(), Counter(), Counter(), Counter()
    by_seqmap_mapq = {}
    by_other_mapq = {level:Counter() for level in ('0', '1-19', '20-59', '60-254', '255_unavailable')}
    with gzip.open(tsv,'wt',encoding='ascii') as output:
        output.write('pair_ordinal\toriginal_name\tend\tcategory\tseqmap_contig\tseqmap_pos\tseqmap_strand\tseqmap_cigar\tseqmap_mapq\tseqmap_nm\tseqmap_reason\tother_contig\tother_pos\tother_strand\tother_cigar\tother_mapq\tother_nm\n')
        for key, source in originals.items():
            a, b = seq.get(key), other.get(key)
            case = classify(a,b)
            name, role = key
            for group in ('all',f'R{role}'):
                cases[group][case] += 1
            if a and a.mapped:
                by_seqmap_mapq.setdefault(a.mapq, Counter())[case] += 1
            if b and b.mapped:
                level = ('255_unavailable' if b.mapq == 255 else '60-254' if b.mapq >= 60 else
                         '20-59' if b.mapq >= 20 else '1-19' if b.mapq else '0')
                by_other_mapq[level][case] += 1
            if a and b and a.mapped and b.mapped:
                exact['both_mapped'] += 1
                exact['within_5bp_and_same_strand'] += a.contig==b.contig and a.reverse==b.reverse and abs(a.pos-b.pos)<=5
                if case=='same_position_and_strand':
                    exact['same_cigar'] += a.cigar==b.cigar
                    exact['same_cigar_and_known_nm'] += a.cigar==b.cigar and a.nm is not None and a.nm==b.nm
                    exact['same_mate_reference_and_position'] += (a.mate_contig,a.mate_pos)==(b.mate_contig,b.mate_pos)
                    same_mapq['other_Q20_to_254'] += 20 <= b.mapq <255
                    same_mapq['other_Q0'] += b.mapq==0
            if case=='other_only':
                reasons[a.reason] += 1
                explanations['other_has_indel'] += 'I' in b.cigar or 'D' in b.cigar
                explanations['other_has_soft_clipping'] += 'S' in b.cigar
                explanations['other_NM_above_two'] += b.nm is not None and b.nm>2
            if role==1:
                mate_case = classify(seq.get((name,2)),other.get((name,2)))
                pair_cases['both_ends_exact_location'] += case==mate_case=='same_position_and_strand'
            def values(read):
                if read is None: return ['.']*6
                return [read.contig if read.mapped else '*',read.pos if read.mapped else 0,
                        ('-' if read.reverse else '+') if read.mapped else '.',read.cigar,read.mapq,
                        read.nm if read.nm is not None else '.']
            row=[source.ordinal,name,role,case,*values(a),a.reason if a else '.',*values(b)]
            output.write('\t'.join(map(str,row))+'\n')
    return dict(reads=len(originals),templates=len(originals)//2,mutually_exclusive=cases,
                among_both_mapped=exact,among_exact_locations=same_mapq,pairs=pair_cases,
                by_other_mapped_mapq=by_other_mapq, by_seqmap_mapped_mapq=by_seqmap_mapq,
                other_only_seqmap_reasons=reasons,other_only_overlapping_features=explanations)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ('r1','r2','seqmap-bam','other-bam','reference-fai','samtools','output'):
        parser.add_argument('--'+name,type=Path,required=True)
    args=parser.parse_args()
    originals=original_reads(args.r1,args.r2)
    reference={name:int(length) for name,length,*_ in (line.split('\t') for line in args.reference_fai.read_text().splitlines())}
    first, stats_first, dict_first=read_bam(args.samtools,args.seqmap_bam,originals,True)
    second, stats_second, dict_second=read_bam(args.samtools,args.other_bam,originals,False)
    args.output.mkdir(parents=True,exist_ok=False)
    agreement=compare(originals,first,second,args.output/'reads.tsv.gz')
    def dictionary_check(dictionary):
        return dict(sequences=len(dictionary),same_names_lengths_and_order=list(dictionary.items())==list(reference.items()),
                    missing_from_bam=sorted(reference.keys()-dictionary.keys()),extra_in_bam=sorted(dictionary.keys()-reference.keys()),
                    different_lengths={k:[reference[k],dictionary[k]] for k in reference.keys()&dictionary.keys() if reference[k]!=dictionary[k]})
    def checksum(path):
        sha = hashlib.sha256()
        with path.open('rb') as stream:
            for block in iter(lambda: stream.read(1024*1024), b''):
                sha.update(block)
        return sha.hexdigest()
    report=dict(agreement=agreement,seqmap=stats_first,other=stats_second,
                dictionaries={label:dictionary_check(d) for label,d in [('seqmap',dict_first),('other',dict_second)]},
                sorted_bam_sha256={label:checksum(p) for label,p in [('seqmap',args.seqmap_bam),('other',args.other_bam)]},
                definition='Primary R1/R2 joined by the original FASTQ template name and mate role. Exact = same contig, strand and 1-based leftmost position. No truth-set inference.')
    (args.output/'agreement.json').write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps(report,sort_keys=True))


if __name__=='__main__':main()
