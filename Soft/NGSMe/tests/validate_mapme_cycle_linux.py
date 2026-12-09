"""Run the real installed tools on a small reproducible paired DNA control in a fresh project."""
import argparse
import csv
import gzip
import json
from pathlib import Path
import random
import subprocess
from uuid import uuid4

from verify_quality_cycle_linux import verify


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', required=True, type=Path, help='Unpacked NGSMe with installed tools')
    args = parser.parse_args()
    app = args.root.resolve()
    project = app / 'projects' / ('MapMe 065 control ' + uuid4().hex[:8])
    raw = project / 'FastQ'
    raw.mkdir(parents=True)
    print(project, flush=True)
    ref = project / 'FASTA' / 'control.fa'
    ref.parent.mkdir()
    rng = random.Random(65029)
    seq = ''.join(rng.choices('ACGT', k=6000))
    ref.write_text('>chr1\n' + seq + '\n')
    position = 3000
    alt = next(c for c in 'ACGT' if c != seq[position-1])
    comp = str.maketrans('ACGT', 'TGCA')
    pairs = 600
    with gzip.open(raw/'sample_R1.fastq.gz','wt') as r1, gzip.open(raw/'sample_R2.fastq.gz','wt') as r2:
        for i in range(pairs):
            # Different fragment starts and sizes preserve independent support after duplicate marking.
            start = rng.randrange(len(seq)-400) if i % 4 else rng.randrange(position-87,position-15)
            end = start + rng.randrange(210,330)
            for role, output, offset in ((1,r1,start),(2,r2,end-100)):
                bases = list(seq[offset:offset+100])
                if (i//4)%2 and offset <= position-1 < offset+100:
                    bases[position-1-offset] = alt
                read = ''.join(bases)
                if role == 2:
                    read = read.translate(comp)[::-1]
                output.write(f'@CTRL:1:FC:1:1:{start}:{i}/{role}\n{read}\n+\n' + 'I'*100 + '\n')
    config = dict(schema_version='2.0.0', reference=str(ref), sample_id='CONTROL',
                  trimmer='cutadapt', mapper='mapme', caller='freebayes', save_space=True,
                  metadata={'platform':'Illumina','study_type':'WGS'}, resources={'cpu':3,'memory_mb':3072})
    path = project / 'config.json'
    path.write_text(json.dumps(config))
    with (project/'console.log').open('w') as log:
        subprocess.run(['bash',app/'ngsme.sh','--full-cycle','--project',project.name,'--config',path],
                       cwd=app, stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT, check=True)
    evidence = verify(project)
    folder = Path(evidence['results_directory'])
    plan = json.loads((folder/'reports/Mapping/genome-plan.json').read_text())
    sam = plan['tools']['samtools']['executable']
    bam = folder/'final.bam'
    assert evidence['bam_records'] == pairs*2
    count_at = {q:int(subprocess.check_output([sam,'view','-c','-q',str(q),bam])) for q in (1,20,30)}
    assert count_at[1] > 0
    assert 'min_mapping_quality' not in plan['calling_options']
    assert not plan['known_sites'] and evidence['step_status']['qc.bqsr.train'] == 'skipped'
    manifest = json.loads((folder/'manifest.json').read_text())
    assert manifest['mapping_quality_warning'] == plan['mapq_warning']
    table, = (folder/'reports/MultiQC').rglob('multiqc_ngsme_mapme.txt')
    with table.open(encoding='utf-8-sig') as stream:
        row, = csv.DictReader(stream, delimiter='\t')
    assert int(row['pairs_read']) == pairs
    assert int(row['mapped_reads']) == evidence['bam_records']
    verification = json.loads((folder/'reports/Mapping/verification.json').read_text())
    quality_counts = {'mapped_mapq0':evidence['bam_records'] - count_at[1],
                      'mapped_ge20':count_at[20], 'mapped_ge30':count_at[30]}
    for key, expected in quality_counts.items():
        assert int(row[key]) == verification[key] == expected, key
    vcf = folder / next(iter(evidence['vcf_records']))
    with (gzip.open(vcf,'rt') if vcf.suffix=='.gz' else vcf.open()) as stream:
        assert any(cols[:2] == ['chr1',str(position)] and cols[3]==seq[position-1] and alt in cols[4].split(',')
                   for line in stream if not line.startswith('#') for cols in [line.split('\t')])
    evidence.update(pairs=pairs, mapq=quality_counts, known_snp=f'chr1:{position} {seq[position-1]}>{alt}',
                    html_bytes=(project/'Results/multiqc_report.html').stat().st_size)
    (project/'verified.json').write_text(json.dumps(evidence, ensure_ascii=False, indent=2))
    print(json.dumps(evidence, ensure_ascii=False, indent=2))


if __name__ == '__main__':
    main()
