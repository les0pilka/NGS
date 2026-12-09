"""Native SeqMap/samtools acceptance: control truth and optional real HG001.

No mocks or replacement mapper. All outputs and commands are retained in --work.
"""
import argparse
from collections import Counter
from itertools import islice
import json
import os
from pathlib import Path
import random
import shutil
import subprocess
import sys

from ngsme_history import seqmap_bam as b


def controls(d):
    d.mkdir()
    rng=random.Random(53119)
    seq=''.join(rng.choices('ACGT',k=80000))
    seq=seq[:60000]+seq[2000:2200]+seq[60200:]
    (d/'reference.fa').write_text('>control description, punctuation: kept\n'+seq+'\n')
    reads=[]
    for i in range(120):
        start=100+i*350
        reads.append((f'known{i}',seq[start:start+100],b.rc(seq[start+200:start+300])))
    reads += [('repeat',seq[2020:2120],b.rc(seq[2400:2500])),
              ('unmapped',''.join(rng.choices('ACGT',k=100)),b.rc(seq[500:600])),
              ('boundary',seq[-98:]+'AC',b.rc(seq[500:600])),
              ('reverse_boundary',b.rc(seq[-98:]+'AC'),b.rc(seq[500:600])),
              ('has_N',seq[1000:1040]+'N'+seq[1041:1100],b.rc(seq[1200:1300])),
              ('mismatch',('A' if seq[1100]!='A' else 'C')+seq[1101:1200],b.rc(seq[1300:1400])),
              ('known0',reads[0][1],reads[0][2]),
              ('short',seq[500:550],b.rc(seq[750:810])),
              ('equal_start',b.rc(seq[45000:45100]),seq[45000:45100]),
              ('same_strand',seq[46000:46100],seq[46200:46300])]
    for role in (1,2):
        with (d/f'R{role}.fastq').open('w') as f:
            for name,*pair in reads:
                s=pair[role-1];q=''.join(chr(33+25+i%16) for i in range(len(s)))
                f.write(f'@{name}/{role} preserved header\n{s}\n+\n{q}\n')
    return len(reads)


def full_output_equivalence(root, seqmap, directory, mismatches=2):
    report={}
    for role in ('R1','R2'):
        output=directory/(role+'.all.tsv')
        argv=[str(seqmap),str(mismatches),str(directory/f'inputs/{role}.fa'),str(directory/'inputs/reference.fa'),
              str(output),'/output_all_matches','/allow_insdel:0','/available_memory:512']
        (directory/(role+'.all.command.json')).write_text(json.dumps(argv))
        with (directory/(role+'.all.log')).open('w') as log:
            subprocess.run(argv,stdout=log,stderr=subprocess.STDOUT,check=True,timeout=60)
        matches={}
        for line in output.read_text().splitlines()[1:]:
            fields=line.split('\t');ref,pos,_,pid,_,score,strand=fields
            matches.setdefault(pid,[]).append((int(score),ref,int(pos),strand))
        n=0
        for line in (directory/(role+'.eland')).read_text().splitlines():
            f=line.split('\t');hits=matches.get(f[0],[]);counter=Counter(x[0] for x in hits)
            assert list(map(int,f[3:6]))==[counter[i] for i in range(3)], (role,f,hits)
            if f[2].startswith('U'):
                best=min(hits);assert sum(x[0]==best[0] for x in hits)==1
                assert (f[6],int(f[7]),'+' if f[8]=='F' else '-')==best[1:]
            n+=1
        report[role]=dict(eland_records=n,full_alignment_rows=sum(map(len,matches.values())),counts_equal=True,unique_coordinates_equal=True)
    (directory/'eland-equivalence.json').write_text(json.dumps(report,indent=2))
    return report


def round_trip(samtools, directory):
    original={}
    for ordinal,(a,c) in enumerate(b.pairs(directory/'inputs/R1.fastq',directory/'inputs/R2.fastq'),1):
        original[(ordinal,1)]=a;original[(ordinal,2)]=c
    argv=[str(samtools),'view',str(directory/'alignments.bam')]
    data=subprocess.check_output(argv,text=True)
    seen=set()
    for line in data.splitlines():
        f=line.split('\t');flag=int(f[1]);tags={x[:2]:x[5:] for x in f[11:]}
        key=(int(tags['zo']),1 if flag&64 else 2);assert key not in seen;seen.add(key)
        read=original[key]
        seq=b.rc(f[9]) if flag&16 else f[9];qual=f[10][::-1] if flag&16 else f[10]
        assert (seq,qual,tags['zh'])==(read.sequence,read.quality,read.header)
        assert int(f[4])==0
    assert seen==set(original)
    return dict(restored_reads=len(seen),sequence_quality_header_exact=True)


def control_coordinates(samtools, directory):
    """Compare actual BAM to known construction coordinates, not to converter output."""
    n=0
    data=subprocess.check_output([str(samtools),'view',str(directory/'alignments.bam')],text=True)
    for line in data.splitlines():
        f=line.split('\t');flag=int(f[1]);tags={x[:2]:x[5:] for x in f[11:]}
        ordinal=int(tags['zo']);role=1 if flag&64 else 2
        if ordinal>120 or flag&4:continue
        expected=100+(ordinal-1)*350+(200 if role==2 else 0)+1
        assert f[2]=='control' and int(f[3])==expected
        assert bool(flag&16)==(role==2) and f[5]=='100M' and tags['NM']=='0'
        n+=1
    assert n>=230
    return dict(known_mapped_records=n,positions_strands_cigar_nm_correct=True)


def replay_native_run(source, destination):
    """Recheck a completed native stage after a converter fix, without remapping.

    This is an acceptance helper, not a silent resume policy. The new report
    explicitly identifies the earlier commands and their hashes. Original FASTQ
    records, source file metadata, command paths/exit codes and all ELAND rows
    are verified. The failed original attempt remains untouched.
    """
    source=source.resolve();destination.mkdir(parents=True,exist_ok=False)
    report=json.loads((source/'report.json').read_text());a=argparse.Namespace(**report['settings'])
    commands=json.loads((source/'commands.json').read_text())
    for path,signature in report['inputs'].items():assert b.stat_signature(path)==signature, path
    native=[c for c in commands if c['label'] in ('seqmap-R1','seqmap-R2')]
    assert len(native)==2 and all(c['exit_code']==0 for c in native)
    for c in native:
        role=c['label'].split('-')[1]
        assert c['argv']==[a.seqmap,str(a.mismatches),str(source/f'inputs/{role}.fa'),
                           str(source/'inputs/reference.fa'),str(source/f'{role}.eland'),
                           '/eland:2','/output_top_matches:2','/allow_insdel:0',f'/available_memory:{a.seqmap_memory_mb}']
    assert (source/'inputs/reference.fa').resolve()==Path(a.reference).resolve()
    frozen=list(b.pairs(source/'inputs/R1.fastq',source/'inputs/R2.fastq'))
    assert list(islice(b.pairs(a.r1,a.r2),len(frozen)))==frozen
    for folder in ('inputs','logs','temporary','native-logs'):(destination/folder).mkdir()
    for rel in ('R1.eland','R2.eland','inputs/R1.fastq','inputs/R2.fastq','inputs/R1.fa','inputs/R2.fa','inputs/reference.fa.fai'):
        shutil.copyfile(source/rel,destination/rel)
    os.symlink(a.reference,destination/'inputs/reference.fa')
    for p in (source/'logs').glob('seqmap-*'):shutil.copyfile(p,destination/'native-logs'/p.name)
    shutil.copyfile(source/'commands.json',destination/'native-commands.json')
    receipt=dict(source_dir=str(source),source_report_sha256=b.digest(source/'report.json'),
                 source_commands_sha256=b.digest(source/'commands.json'),original_fastq_prefix_verified=True,
                 files={p.name:b.digest(p) for p in source.glob('*.eland')},
                 note='Real SeqMap ELAND reused after converter correction; no simulated mapper and no remapping.')
    a.output_dir=str(destination)
    report.update(status='running',settings=vars(a),native_replay=receipt)
    report.pop('error',None)
    b.atomic(destination/'report.json',b.encoded(report,True))
    ref=b.Reference(destination/'inputs/reference.fa');runner=b.Processes(destination,a.timeout)
    selection=dict(pairs=len(frozen),reads=2*len(frozen),sampling='first synchronized HG001 pairs; native stage replay',
                   bases=[sum(len(pair[i].sequence) for pair in frozen) for i in (0,1)],
                   phred_above_70=sum(ord(q)-33>70 for pair in frozen for read in pair for q in read.quality))
    try:
        metrics,verification=b.convert_to_bam(a,destination,ref,runner,selection)
        assert b.digest(a.reference)==ref.sha256
        os.replace(destination/'.pending.bam',destination/'alignments.bam')
        os.replace(destination/'.pending.bam.bai',destination/'alignments.bam.bai')
        report.update(status='succeeded',calling_ready=False,selection=selection,alignments=metrics,verification=verification,
                      reference_sha256=ref.sha256,mapq_histogram={'0':selection['reads']},strelka_tier1_candidate_reads=0,
                      calling_blockers=['Uncalibrated MAPQ 0; sparse WGS prefix cannot support biological calling.'],
                      frozen_input_sha256={str(p.relative_to(destination)):b.digest(p) for p in (destination/'inputs').iterdir() if not p.is_symlink()},
                      artifacts={p.name:dict(bytes=p.stat().st_size,sha256=b.digest(p)) for p in
                                 (destination/'alignments.bam',destination/'alignments.bam.bai',destination/'R1.eland',destination/'R2.eland')})
        b.atomic(destination/'report.json',b.encoded(report,True))
        return report
    except BaseException as e:
        runner.stop();report.update(status='failed',error=str(e));b.atomic(destination/'report.json',b.encoded(report,True));raise
    finally:ref.close()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,required=True);p.add_argument('--work',type=Path,required=True)
    p.add_argument('--hg001',action='store_true');p.add_argument('--pairs',type=int,default=1000)
    p.add_argument('--replay-native',type=Path,help='Recheck actual completed HG001 ELAND after a conversion-only fix')
    a=p.parse_args();root=a.root.resolve();work=a.work.resolve();work.mkdir(parents=True,exist_ok=True)
    assert not (a.hg001 and a.replay_native)
    envs=Path.home()/'.local/share/ngsme/envs'
    seqmap=envs/'ngsme-seqmap/bin/seqmap';samtools=envs/'ngsme-samtools/bin/samtools'
    control=work/'control-inputs';n=controls(control)
    results=[];control_fingerprints=[]
    for processes in (1,2):
        out=work/f'control-p{processes}'
        cmd=[sys.executable,'-m','ngsme_history.seqmap_bam','--r1',str(control/'R1.fastq'),'--r2',str(control/'R2.fastq'),
             '--reference',str(control/'reference.fa'),'--output-dir',str(out),'--sample-id','control','--library-id','control-library',
             '--seqmap',str(seqmap),'--samtools',str(samtools),'--max-pairs',str(n),'--processes',str(processes)]
        with (work/f'control-p{processes}.log').open('w') as log:
            subprocess.run(cmd,cwd=root,stdout=log,stderr=subprocess.STDOUT,check=True,timeout=120)
        report=json.loads((out/'report.json').read_text());assert not report['calling_ready']
        assert report['verification']['proper_pair_records']>0
        for reason in ('ambiguous_best','no_match','boundary_truncated','ambiguous_bases'):
            assert report['alignments']['R1'].get(reason,0)>0,(reason,report['alignments'])
        equivalence=full_output_equivalence(root,seqmap,out)
        restored=round_trip(samtools,out)
        fingerprint=report['verification']['fingerprint'];control_fingerprints.append(fingerprint)
        results.append(dict(case=f'control-p{processes}',status='passed',equivalence=equivalence,round_trip=restored,
                            truth=control_coordinates(samtools,out)))
        print(json.dumps(results[-1]),flush=True)
    assert control_fingerprints[0]==control_fingerprints[1],'Concurrency changed BAM content'
    if a.hg001:
        inp=Path.home()/'projects/test';reference=root/'projects/mytest/Fasta/GCF_000001405.40_GRCh38.p14_genomic.fna'
        out=work/'hg001'
        cmd=[sys.executable,'-m','ngsme_history.seqmap_bam','--r1',str(inp/'U0a_CGATGT_L001_R1_001.fastq.gz'),
             '--r2',str(inp/'U0a_CGATGT_L001_R2_001.fastq.gz'),'--reference',str(reference),'--output-dir',str(out),
             '--sample-id','HG001','--library-id','RM8398-U0a','--read-group','H814YADXX.L001','--dataset-id','HG001-L001-001',
             '--seqmap',str(seqmap),'--samtools',str(samtools),'--max-pairs',str(a.pairs),'--processes','2']
        (work/'hg001.command.json').write_text(json.dumps(cmd,indent=2))
        with (work/'hg001.log').open('w') as log:
            subprocess.run(cmd,cwd=root,stdout=log,stderr=subprocess.STDOUT,check=True,timeout=1800)
        report=json.loads((out/'report.json').read_text());assert report['selection']['pairs']==a.pairs
        results.append(dict(case='HG001',status='passed',round_trip=round_trip(samtools,out),verification=report['verification']))
        print(json.dumps(results[-1]),flush=True)
    if a.replay_native:
        out=work/'hg001';report=replay_native_run(a.replay_native,out)
        results.append(dict(case='HG001-native-replay',status='passed',round_trip=round_trip(samtools,out),
                            verification=report['verification'],native_replay=report['native_replay']))
        print(json.dumps(results[-1]),flush=True)
    (work/'acceptance.json').write_text(json.dumps(dict(cases=results,concurrency_equivalent=True),indent=2))


if __name__=='__main__':main()
