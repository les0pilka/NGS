"""Independent verification of SeqMap TSV against original FASTA and input probes.

For /output_all_matches, substitutions only (/allow_insdel:0). Does not run a
mapper or modify inputs. Supply a FASTA .fai generated separately by SAMtools.
"""
import argparse
import csv
import json
from pathlib import Path

COMPLEMENT=str.maketrans('ACGTNRYKMSWBDHV','TGCANYRMKSWVHDB')


def verify(matches, reference, index, probes, maximum=2):
    positions={}
    for line in Path(index).read_text(encoding='ascii').splitlines():
        values=line.split('\t')
        if len(values)<5: raise ValueError('Incomplete FASTA index')
        positions[values[0]]=list(map(int,values[1:5]))
    sequences={};name=None
    with Path(probes).open(encoding='ascii') as f:
        for line in f:
            if line.startswith('>'):
                name=line[1:].split()[0]
                if name in sequences: raise ValueError('Duplicate probe ID')
                sequences[name]=''
            else:
                if name is None: raise ValueError('Missing FASTA header')
                sequences[name]+=line.strip().upper()
    observed=set();refs=set();rows=0;plus=0;minus=0
    with Path(reference).open('rb') as fasta,Path(matches).open(encoding='ascii',newline='') as f:
        reader=csv.DictReader(f,delimiter='\t')
        required={'trans_id','trans_coord','target_seq','probe_id','probe_seq','num_mismatch','strand'}
        if not required <= set(reader.fieldnames or []): raise ValueError('Unknown SeqMap TSV format')
        for row in reader:
            rows+=1
            probe=sequences[row['probe_id']];target=row['target_seq'].upper()
            if probe!=row['probe_seq'].upper(): raise ValueError(f'Input probe differs at row {rows}')
            size,offset,bases,width=positions[row['trans_id'].split()[0]]
            start=int(row['trans_coord'])-1;length=len(target)
            if not (0<=start and start+length<=size): raise ValueError(f'Coordinate outside FASTA at row {rows}')
            fasta.seek(offset+start//bases*width+start%bases)
            raw=fasta.read(length+(length//bases+2)*(width-bases))
            expected=raw.replace(b'\n',b'').replace(b'\r',b'')[:length].decode('ascii').upper()
            if row['strand']=='-': expected=expected.translate(COMPLEMENT)[::-1];minus+=1
            elif row['strand']=='+':plus+=1
            else:raise ValueError(f'Unknown strand at row {rows}')
            if expected!=target: raise ValueError(f'Reference sequence/coordinate differs at row {rows}')
            if len(probe)!=length: raise ValueError('Only equal-length substitution alignments supported')
            mismatches=sum(x!=y for x,y in zip(probe,target))
            if mismatches!=int(row['num_mismatch']) or mismatches>maximum:
                raise ValueError(f'Mismatch count differs at row {rows}')
            observed.add(row['probe_id']);refs.add(row['trans_id'])
    return dict(status='verified',scope='all TSV rows; independent FASTA coordinates, strand, input sequence, substitution counts',
                alignment_rows=rows,input_reads=len(sequences),reads_with_match=len(observed),
                reads_without_match=len(sequences)-len(observed),plus_strand_rows=plus,minus_strand_rows=minus,
                reference_sequences_with_matches=len(refs),maximum_substitutions=maximum,
                reference_sequences=len(positions),reference_bases=sum(v[0] for v in positions.values()))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('matches','reference','index','probes','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--maximum',type=int,default=2)
    a=p.parse_args()
    if a.output.resolve() in {x.resolve() for x in (a.matches,a.reference,a.index,a.probes)}:
        p.error('Output must not overwrite input')
    result=verify(a.matches,a.reference,a.index,a.probes,a.maximum)
    a.output.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(result,ensure_ascii=False))


if __name__=='__main__':main()
