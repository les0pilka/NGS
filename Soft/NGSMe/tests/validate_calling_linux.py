"""Exercise installed callers on one diploid SNP. Writes only to the selected test project."""
import argparse
import gzip
import json
import os
from pathlib import Path
import random
import subprocess
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from ngsme_history import bridge, calling
from ngsme_history.caller_profiles import FIELDS
from ngsme_history.io import atomic, encoded
from ngsme_history.writer import History


def fixture(project, sam):
    directory = project/'FASTA'
    directory.mkdir(parents=True,exist_ok=True)
    ref = directory/'control genome.fa'
    bam = project/'control reads.bam'
    if bam.is_file(): return ref,bam
    rng = random.Random(11192026)
    sequence = ''.join(rng.choice('ACGT') for _ in range(4000))
    ref.write_text('>chr1\n'+'\n'.join(sequence[i:i+80] for i in range(0,len(sequence),80))+'\n')
    text = ['@HD\tVN:1.6\tSO:unsorted','@SQ\tSN:chr1\tLN:4000','@RG\tID:rg1\tSM:CONTROL\tPL:ILLUMINA']
    for i in range(200):
        left = rng.randint(1360,1470)
        right = rng.randint(1475,1499)
        alt = i%2
        for pos,other,flag,span in [(left,right,99,right+149-left+1),(right,left,147,-(right+149-left+1))]:
            bases = list(sequence[pos-1:pos-1+150])
            if alt and pos <= 1500 < pos+150:
                bases[1500-pos] = 'C' if sequence[1499] != 'C' else 'T'
            text.append('\t'.join(map(str,[f'pair{i}',flag,'chr1',pos,60,'150M','=',other,span,''.join(bases),'I'*150,'RG:Z:rg1'])))
    subprocess.run([sam,'sort','-o',bam,'-'],input='\n'.join(text)+'\n',text=True,check=True)
    (project/'control targets.bed').write_text('chr1\t1200\t1900\n')
    return ref,bam


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('project',type=Path)
    parser.add_argument('tools',nargs='*')
    parser.add_argument('--envs',type=Path,default=Path.home()/'.local/share/ngsme/envs')
    parser.add_argument('--conda',type=Path,default=Path.home()/'miniforge3/bin/conda')
    args=parser.parse_args()
    root=args.project.resolve()
    sam=args.envs/'ngsme-samtools'
    ref,bam=fixture(root,sam/'bin/samtools')
    failed=0
    for tool in args.tools or FIELDS:
        prefix=args.envs/('ngsme-'+tool)
        if tool=='strelka' and not prefix.is_dir(): prefix=args.envs/'ngsme-strelka2'
        opts={key:default for key,_,default,_ in FIELDS[tool]}
        if tool=='clair3': opts['model_path']=str(prefix/'bin/models/ilmn')
        try:
            plan=calling.make_plan(root,args.conda,prefix,sam,tool,opts,dict(reference=ref,bam=bam,targets=root/'control targets.bed'))
            with tempfile.TemporaryDirectory(dir=root) as tmp:
                ctx=Path(tmp)/'context.json'; draft=Path(tmp)/'draft.json'
                atomic(draft,encoded(plan,True))
                bridge.session(root,ctx)
                try: rc=calling.execute(ctx,draft)
                finally: bridge.close(ctx)
            run=Path(plan['directory'])
            print(tool, 'exit', rc, run, flush=True)
            assert rc==0
            path=next(p for p in (run/'results').iterdir() if p.name.endswith(('.vcf','.vcf.gz')))
            with (gzip.open if path.name.endswith('.gz') else open)(path,'rt') as src:
                positions=[int(line.split('\t')[1]) for line in src if not line.startswith('#')]
            print(tool,'VCF records',len(positions),'known SNP at 1500:',1500 in positions,flush=True)
            if tool in ('bcftools','freebayes','varscan'): assert 1500 in positions
        except Exception as exc:
            failed+=1
            print(tool,type(exc).__name__,str(exc),file=sys.stderr,flush=True)
    History(root).read(verify=True)
    return int(bool(failed))


if __name__=='__main__':
    sys.exit(main())
