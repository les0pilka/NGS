"""Real Linux integration checks for NGSMe. Run with --help for the two stages."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import json
import os
from pathlib import Path
import random
import subprocess
import tempfile
import time


ADAPTERS = ('AGATCGGAAGAGCACACGTCTGAACTCCAGTCA', 'AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT')
COMPLEMENT = str.maketrans('ACGTN', 'TGCAN')
LANES = ('adapter', 'quality', 'clean')


def reverse(sequence):
    return sequence.translate(COMPLEMENT)[::-1]


def read(path):
    return json.loads(Path(path).read_text())


def save(path, value):
    Path(path).write_text(json.dumps(value, indent=2, ensure_ascii=False) + '\n')


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as inp:
        for block in iter(lambda: inp.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def make_library(raw, genome, sites, converted):
    rng = random.Random(314107)
    layout = {}
    for lane, kind in enumerate(LANES, 1):
        files = [raw / f'CONTROL_L00{lane}_R{mate}_001.fastq.gz' for mate in (1, 2)]
        with gzip.open(files[0], 'wt') as one, gzip.open(files[1], 'wt') as two:
            for i in range(2800):
                length = rng.randint(180, 320)
                if kind == 'adapter' and i % 100 < 45:
                    length = rng.randint(15, 19) if i % 100 < 2 else rng.randint(58, 83)
                start = rng.randrange(150, len(genome) - length - 150)
                fragment = list(genome[start:start + length])
                edits = [(sites['heterozygous'], 'T', i % 2 == 0),
                         (sites['homozygous'], 'A', True),
                         (sites['deletion'], '', i % 2 == 1),
                         (sites['conversion'], 'T', converted and i % 4 != 0)]
                for coord, allele, active in edits:
                    if active and start <= coord < start + length:
                        fragment[coord - start] = allele
                fragment = ''.join(fragment)
                flipped = bool(rng.getrandbits(1))
                first = reverse(fragment) if flipped else fragment
                name = f'control-L{lane}-{i:05d}'
                layout[name] = [start + 1, start + length, flipped]
                for mate, (out, seq) in enumerate(((one, first), (two, reverse(first))), 1):
                    # Short inserts expose the correct 3-prime adapter on each mate.
                    seq = (seq + ADAPTERS[mate - 1] * 4)[:100]
                    qual = list('I' * 100)
                    if i % 11 == 0:
                        qual[10 + i % 49] = '#'
                    if kind == 'quality':
                        qual[72:] = '#' * 28
                    out.write(f'@{name}/{mate}\n{seq}\n+\n{"".join(qual)}\n')
    return layout


def prepare(root, work):
    if (work / 'cases.json').exists():
        raise ValueError('Use a new work directory to start another test.')
    work.mkdir(parents=True, exist_ok=True)
    shared = work / 'shared inputs'
    shared.mkdir()
    rng = random.Random(610031)
    genome = ''.join(rng.choices('ACGT', k=24000))
    ref = shared / 'control genome.fa'
    ref.write_text('>ctrl\n' + '\n'.join(genome[i:i+60] for i in range(0, len(genome), 60)) + '\n')
    adapters = shared / 'confirmed adapters.fa'
    adapters.write_text(f'>Read1\n{ADAPTERS[0]}\n>Read2\n{ADAPTERS[1]}\n')
    # All coordinates below are zero-based offsets in the unmodified reference.
    deletion = next(i for i in range(15000, 15100) if genome[i] not in (genome[i-1], genome[i+1]))
    sites = dict(heterozygous=genome.index('A', 5000), homozygous=genome.index('T', 10000),
                 deletion=deletion, conversion=genome.index('C', 20000))
    truth = [[sites['heterozygous']+1, 'A', 'T', '0/1'], [sites['homozygous']+1, 'T', 'A', '1/1'],
             [deletion, genome[deletion-1:deletion+1], genome[deletion-1], '0/1']]
    save(work / 'truth.json', dict(genetic=truth, technical_site=[sites['conversion']+1, 'C', 'T']))
    known = shared / 'known sites.vcf'
    known.write_text('##fileformat=VCFv4.2\n##contig=<ID=ctrl,length=24000>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n' +
                     ''.join(f'ctrl\t{pos}\t.\t{ref_base}\t{alt}\t.\tPASS\t.\n' for pos,ref_base,alt,_ in truth))
    projects = root / 'projects'
    projects.mkdir(exist_ok=True)
    cases = {}
    for key in ('native', 'converted', 'se', 'orphan', 'invalid_conversion', 'unknown_adapter'):
        project = Path(tempfile.mkdtemp(prefix=f'QA C3F {key} ', dir=projects))
        cases[key] = str(project)
        raw = project / 'FastQ'
        raw.mkdir()
        if key in ('native', 'converted'):
            layout = make_library(raw, genome, sites, key == 'converted')
            if key == 'native':
                save(work / 'layout.json', layout)
        else:
            origin = Path(cases['native']) / 'FastQ'
            for mate in ((1,) if key in ('se', 'orphan') else (1, 2)):
                src = origin / f'CONTROL_L001_R{mate}_001.fastq.gz'
                os.link(src, raw / ('single.fastq.gz' if key == 'se' else src.name))
        md = dict(platform='Illumina', study_type='WGS')
        if key != 'unknown_adapter':
            md['adapter_fasta'] = str(adapters)
        config = dict(schema_version='2.0.0', sample_id='C3F', trimmer='cutadapt', mapper='hisat-3n',
                      caller='freebayes', reference=str(ref), known_sites=[str(known)], mode='se' if key == 'se' else 'auto',
                      platform='illumina', library='dna', metadata=md, save_space=key != 'native',
                      resources=dict(cpu=4, max_jobs=1, max_threads=1, minimum_free_mb=32),
                      mapping_options=dict(base_change='G,G' if key == 'invalid_conversion' else 'C,T'),
                      calling_options=dict(ploidy='2', alt_count='2'))
        save(project / 'config.json', config)
        save(project / 'raw.sha256.json', {p.name: sha(p) for p in raw.iterdir()})
    save(work / 'cases.json', cases)
    return cases


def run_case(root, entry):
    key, path = entry
    project = Path(path)
    start = time.monotonic()
    with (project / 'console.log').open('w') as log:
        p = subprocess.run(['bash', str(root / 'ngsme.sh'), '--full-cycle', '--project', project.name,
                            '--config', str(project / 'config.json')], cwd=root, stdin=subprocess.DEVNULL,
                           stdout=log, stderr=subprocess.STDOUT)
    result = dict(exit_code=p.returncode, wall_seconds=round(time.monotonic()-start, 2))
    save(project / 'execution.json', result)
    print(key, result, flush=True)
    return key, result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('stage', choices=['run', 'verify'])
    p.add_argument('--root', type=Path, required=True, help='NGSMe installation with configured tools')
    p.add_argument('--work', type=Path, required=True, help='Evidence directory, new for the run stage')
    p.add_argument('--samtools', type=Path, default=Path('samtools'))
    p.add_argument('--bcftools', type=Path, default=Path('bcftools'))
    a = p.parse_args()
    root, work = a.root.resolve(), a.work.resolve()
    if a.stage == 'run':
        cases = prepare(root, work)
        with ThreadPoolExecutor(max_workers=2) as pool:
            results = dict(pool.map(lambda e: run_case(root, e), cases.items()))
        if any((r['exit_code'] == 0) != (k in ('native', 'converted', 'se')) for k,r in results.items()):
            raise SystemExit('Unexpected status. See case console.log files.')
    else:
        from verify_cutadapt_hisat3n_freebayes import verify
        verify(root, work, str(a.samtools), str(a.bcftools))


if __name__ == '__main__':
    main()
