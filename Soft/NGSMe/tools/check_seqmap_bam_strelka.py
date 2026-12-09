"""Real Strelka2 format smoke test; never changes BAM MAPQ or claims calibration.

Runs the standard workflow first. A separate diagnostic disables adaptive error
estimation only, because the bounded low-coverage subset has no MAPQ>=20 reads.
Neither diagnostic VCF is a biological result.
"""
import argparse
from collections import Counter
import configparser
import gzip
import hashlib
import json
import os
from pathlib import Path
import signal
import subprocess
import time


def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for x in iter(lambda:f.read(1024*1024),b''):h.update(x)
    return h.hexdigest()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--bam-dir',type=Path,required=True);p.add_argument('--output-dir',type=Path,required=True)
    p.add_argument('--strelka-prefix',type=Path,required=True);p.add_argument('--samtools',type=Path,required=True)
    p.add_argument('--timeout',type=int,default=300)
    a=p.parse_args();d=a.output_dir.resolve();d.mkdir(parents=True,exist_ok=False)
    bam=a.bam_dir.resolve()/'alignments.bam';ref=a.bam_dir.resolve()/'inputs/reference.fa'
    original=sha(bam);commands=[]
    def save(): (d/'commands.json').write_text(json.dumps(commands,indent=2))
    def run(label,argv,timeout=None):
        args=list(map(str,argv));start=time.monotonic()
        env=os.environ.copy();env['PATH']=str(a.strelka_prefix/'bin')+os.pathsep+env['PATH']
        record=dict(label=label,argv=args,exit_code=None);commands.append(record);save()
        with (d/(label+'.log')).open('w') as log:
            proc=subprocess.Popen(args,stdout=log,stderr=subprocess.STDOUT,env=env,start_new_session=True)
            try: code=proc.wait(timeout=timeout or a.timeout)
            except subprocess.TimeoutExpired:
                os.killpg(proc.pid,signal.SIGTERM)
                try:proc.wait(timeout=5)
                except subprocess.TimeoutExpired:os.killpg(proc.pid,signal.SIGKILL);proc.wait()
                code=124
        record.update(exit_code=code,seconds=round(time.monotonic()-start,3));save()
        print(json.dumps(record),flush=True)
        return code
    config=a.strelka_prefix/'bin/configureStrelkaGermlineWorkflow.py'
    python=a.strelka_prefix/'bin/python'
    ini=Path(str(config.resolve())+'.ini')
    cp=configparser.ConfigParser();cp.read(ini)
    threshold=int(cp['StrelkaGermline']['minMapq'])
    (d/'germline-defaults.ini').write_bytes(ini.read_bytes())
    assert run('bam-records',[a.samtools,'view',bam])==0
    rows=[line.split('\t') for line in (d/'bam-records.log').read_text().splitlines()]
    mapq=Counter(int(f[4]) for f in rows)
    eligible=[f for f in rows if int(f[4])>=threshold and int(f[1])&3==3 and not int(f[1])&(4|8|256|512|1024|2048)]
    assert not eligible and set(mapq)=={0},'Unexpected MAPQ policy'
    # Anchor the format test to real mapped records, without using a truth VCF.
    mapped=[f for f in rows if not int(f[1])&4]
    assert mapped,'No mapped records for the regional format check'
    first=mapped[0];start=max(0,int(first[3])-1-500);end=int(first[3])+len(first[9])+500
    bed=d/'call-region.bed';bed.write_text(f'{first[2]}\t{start}\t{end}\n')
    bins=a.samtools.parent
    assert run('bgzip',[bins/'bgzip','-k',bed])==0
    assert run('tabix',[bins/'tabix','-p','bed',str(bed)+'.gz'])==0
    workflows={}
    for name,extra in [('default',[]),('format-diagnostic',['--disableSequenceErrorEstimation'])]:
        work=d/name
        cmd=[python,config,'--bam',bam,'--referenceFasta',ref,'--callRegions',str(bed)+'.gz','--runDir',work,*extra]
        configured=run(name+'-configure',cmd)
        result=dict(configuration_exit=configured,diagnostic_only=True,extra_configuration_arguments=extra)
        if configured==0:
            result['workflow_exit']=run(name+'-run',[python,work/'runWorkflow.py','-m','local','-j','1','-g','2'])
            vcf=work/'results/variants/variants.vcf.gz'
            if vcf.is_file():
                with gzip.open(vcf,'rt') as f: result['variant_records']=sum(not line.startswith('#') for line in f)
            gvcf=work/'results/variants/genome.S1.vcf.gz'
            if gvcf.is_file():
                depth=Counter();genotypes=Counter();filters=Counter();n=0
                with gzip.open(gvcf,'rt') as f:
                    for line in f:
                        if line.startswith('#'):continue
                        fields=line.rstrip('\n').split('\t');n+=1
                        values=dict(zip(fields[8].split(':'),fields[9].split(':')))
                        depth[values.get('DP','missing')]+=1;genotypes[values.get('GT','missing')]+=1;filters[fields[6]]+=1
                result['gvcf']=dict(records=n,depth_histogram=dict(depth),genotype_histogram=dict(genotypes),filters=dict(filters))
        workflows[name]=result
    assert sha(bam)==original,'Strelka smoke test changed BAM'
    report=dict(schema_version='1.0.0',strelka_version='2.9.10',bam_sha256=original,bam_unchanged=True,
                default_min_mapq=threshold,mapq_histogram=dict(mapq),tier1_candidate_reads=len(eligible),
                region=dict(contig=first[2],start_0based=start,end=end),workflows=workflows,
                format_accepted=workflows['format-diagnostic'].get('workflow_exit')==0,
                calling_ready=False,
                reasons=['No calibrated MAPQ: all input alignments have MAPQ 0.',
                         'A small WGS prefix has inadequate coverage for a biological variant comparison.'],
                interpretation='Successful configuration/workflow proves format acceptance only. No biological VCF is claimed.')
    (d/'strelka-compatibility.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report),flush=True)


if __name__=='__main__':main()
