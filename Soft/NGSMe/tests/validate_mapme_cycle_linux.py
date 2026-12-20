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


def control_window(reference):
    """Read a fixed unmasked window on the full native calibration reference."""
    contig = 'NC_000001.11'
    offset = 50_419_133
    with reference.open('rb') as stream:
        assert stream.readline().split()[0] == ('>' + contig).encode()
        first = stream.tell()
        row = stream.readline()
        width = len(row.rstrip(b'\r\n'))
        stream.seek(first + (offset // width) * len(row) + offset % width)
        sequence = b''.join(stream.read(1800).splitlines())[:1400]
    assert len(sequence) == 1400 and set(sequence) <= set(b'ACGT'), 'Unexpected GRCh38 control window'
    return contig, offset, sequence.decode()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', required=True, type=Path, help='Unpacked NGSMe with installed tools')
    parser.add_argument('--reference', required=True, type=Path, help='Full GCF_000001405.40 GRCh38.p14 genomic FASTA')
    parser.add_argument('--mapme-index', type=Path, help='Optional prebuilt MapMe index for that exact reference')
    parser.add_argument('--grouped', action='store_true', help='Two libraries in one MapMe process, cleanup and MultiQC')
    args = parser.parse_args()
    app = args.root.resolve()
    project = app / 'projects' / ('MapMe 067 control ' + uuid4().hex[:8])
    raw = project / 'FastQ'
    raw.mkdir(parents=True)
    print(project, flush=True)
    ref = args.reference.resolve(strict=True)
    rng = random.Random(65029)
    contig, offset0, seq = control_window(ref)
    position = len(seq) // 2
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
                  metadata={'platform':'Illumina','study_type':'WGS'}, resources={'cpu':3,'memory_mb':6144})
    if args.grouped:
        config.update(read_libraries={'J0001': 'LIB_A', 'J0002': 'LIB_B'})
        config['resources']['cpu'] = 4
        config.update(mapme_dynamic_threads=True, mapme_merge_queue_mb=8192)
        for role in (1, 2):
            source = raw/f'sample_R{role}.fastq.gz'
            with gzip.open(source, 'rt') as stream:
                lines = stream.readlines()
            source.rename(project/source.name)
            for i, subset in enumerate((lines[:2*pairs], lines[2*pairs:])):
                with gzip.open(raw/f'lane{i}_R{role}.fastq.gz', 'wt') as out:
                    out.writelines(subset)
    if args.mapme_index:
        config['mapme_index'] = str(args.mapme_index.resolve(strict=True))
    bed = project/'control.bed'
    bed.write_text(f'{contig}\t{offset0}\t{offset0+len(seq)}\n')
    config['targets'] = str(bed)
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
    assert 0 < evidence['bam_records'] <= pairs*2
    count_at = {q:int(subprocess.check_output([sam,'view','-c','-q',str(q),bam])) for q in (1,20,30)}
    assert count_at[30] > 0, 'Known high-complexity control should exercise calibrated MAPQ ≥30'
    assert 'min_mapping_quality' not in plan['calling_options']
    assert not plan['known_sites'] and evidence['step_status']['qc.bqsr.train'] == 'skipped'
    manifest = json.loads((folder/'manifest.json').read_text())
    assert manifest['mapping_quality_warning'] == plan['mapq_warning']
    table, = (folder/'reports/MultiQC').rglob('multiqc_ngsme_mapme.txt')
    with table.open(encoding='utf-8-sig') as stream:
        rows = list(csv.DictReader(stream, delimiter='\t'))
    lanes = 2 if args.grouped else 1
    assert len(rows) == evidence['lanes'] == lanes
    expected_version = json.loads((app/'third_party/mapme/BUILD.json').read_text())['version']
    assert plan['tools']['mapme']['version'] == 'mapme ' + expected_version
    assert all(int(r['pairs_read']) == pairs//lanes and r['version'] == expected_version for r in rows)
    timeline = (folder/'reports/Mapping/timeline.jsonl').read_text().splitlines()
    access = [row for row in map(json.loads, timeline) if row['event'] == 'mapme.index_access']
    assert access and access[0]['index_access'] in ('resident', 'paged')
    assert access[0]['lanes'] == [job['id'] for job in plan['jobs']]
    evidence.update(mapme_version=expected_version, index_access=access)
    row = {key: sum(int(r[key]) for r in rows) for key in
           ('pairs_read', 'mapped_reads', 'mapped_mapq0', 'mapped_ge20', 'mapped_ge30')}
    assert int(row['pairs_read']) == pairs
    assert int(row['mapped_reads']) == evidence['bam_records']
    verification = json.loads((folder/'reports/Mapping/verification.json').read_text())
    if args.grouped:
        assert plan['mapme_group_size'] == 'auto'
        assert plan['mapme_dynamic_threads'] is True and plan['mapme_merge_queue_mb'] == 8192
        timeline = project/'runs'/evidence['run_id']/'mapping/timeline.jsonl'
        events = [json.loads(line) for line in timeline.read_text().splitlines()]
        queue, = [event for event in events if event['event'] == 'mapme.merge_queue']
        assert queue['merge_count'] == 1
        ledger = Path(verification['mapme_groups_file'])
        assert ledger.read_bytes() == (folder/'reports/Mapping/mapme-groups.json').read_bytes()
        info = json.loads(ledger.read_text())
        group, = info['groups']
        assert info['status'] == 'completed' and group['lanes'] == ['J0001', 'J0002']
        assert group['index_load_count'] == group['model_load_count'] == 1
        assert not list((ledger.parent/'groups').rglob('*.bam'))
        assert all(Path(p).is_file() for p in verification['mapme_summaries'])
        header = subprocess.check_output([sam, 'view', '-H', bam], text=True)
        groups = [line.split('\t') for line in header.splitlines() if line.startswith('@RG')]
        assert len(groups) == 2
        for gid, library in config['read_libraries'].items():
            assert any({'ID:'+gid, 'LB:'+library, 'SM:CONTROL'} <= set(tags) for tags in groups)
        evidence.update(group=group, sampled_usage=info['sampled_usage'], read_groups=groups)
    quality_counts = {'mapped_mapq0':evidence['bam_records'] - count_at[1],
                      'mapped_ge20':count_at[20], 'mapped_ge30':count_at[30]}
    for key, expected in quality_counts.items():
        assert int(row[key]) == verification[key] == expected, key
    vcf = folder / next(iter(evidence['vcf_records']))
    with (gzip.open(vcf,'rt') if vcf.suffix=='.gz' else vcf.open()) as stream:
        assert any(cols[:2] == [contig,str(offset0+position)] and cols[3]==seq[position-1] and alt in cols[4].split(',')
                   for line in stream if not line.startswith('#') for cols in [line.split('\t')])
    evidence.update(pairs=pairs, mapq=quality_counts, known_snp=f'{contig}:{offset0+position} {seq[position-1]}>{alt}',
                    html_bytes=(project/'Results/multiqc_report.html').stat().st_size)
    (project/'verified.json').write_text(json.dumps(evidence, ensure_ascii=False, indent=2))
    print(json.dumps(evidence, ensure_ascii=False, indent=2))


if __name__ == '__main__':
    main()
