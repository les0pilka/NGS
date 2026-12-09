"""Exercise two projects in one installation: full cycle and standalone mapping.

Run with the installed Analyzer Python. Both projects use native HISAT2, a common
tool registry and a held legacy lock. The test synchronizes the start of the two
aligner commands; success requires overlapping native CPU work and verified BAMs.
"""
import argparse
from contextlib import ExitStack
import fcntl
import gzip
import json
import os
from pathlib import Path
import random
import shutil
import subprocess
import sys
import time

from ngsme_history.writer import History


def save(path, value):
    path.write_text(json.dumps(value, indent=2, ensure_ascii=False) + '\n', encoding='utf-8')


def make_reads(directory, count):
    rng = random.Random(6417)
    genome = ''.join(rng.choices('ACGT', k=120000))
    ref = directory/'control.fa'
    ref.write_text('>control\n' + genome + '\n')
    genome = genome[:60000] + ('T' if genome[60000] == 'A' else 'A') + genome[60001:]
    mates = [directory/f'control_R{mate}.fastq.gz' for mate in (1, 2)]
    complement = str.maketrans('ACGT', 'TGCA')
    with gzip.open(mates[0], 'wt') as r1, gzip.open(mates[1], 'wt') as r2:
        for i in range(count):
            pos = rng.randrange(len(genome)-300)
            for out, mate, seq in ((r1, 1, genome[pos:pos+90]),
                                   (r2, 2, genome[pos+210:pos+300].translate(complement)[::-1])):
                out.write(f'@control-{i}/{mate}\n{seq}\n+\n' + 'I'*len(seq) + '\n')
    return ref, mates


def start_gate(work):
    # Activate the actual Conda environment first. Only synchronize its HISAT2
    # alignment command; version checks, indexing and every other tool run normally.
    proxy = work/'conda'
    proxy.write_text("""#!/usr/bin/python3
import os, sys
from pathlib import Path
args = sys.argv[1:]
if args[:1] == ['run'] and '--prefix' in args:
    exe = args.index('--prefix') + 2
    if Path(args[exe]).name == 'hisat2' and '-x' in args[exe+1:]:
        args.insert(exe, str(Path(__file__).with_name('align-together')))
real = os.environ['NGSME_TEST_CONDA']
os.execv(real, [real, *args])
""")
    gate = work/'align-together'
    gate.write_text("""#!/usr/bin/python3
import os, sys, time
from pathlib import Path
root = Path(__file__).parent
(root / (os.environ['NGSME_TEST_SAMPLE'] + '.ready')).touch()
deadline = time.monotonic() + 240
while not all((root / (name + '.ready')).is_file() for name in ('Cycle', 'Mapping')):
    if time.monotonic() >= deadline:
        sys.exit('The two independent runs did not reach HISAT2 together')
    time.sleep(.03)
os.execv(sys.argv[1], sys.argv[1:])
""")
    for executable in (proxy, gate):
        executable.chmod(0o755)
    return proxy


def native_cpu(projects):
    active = {}
    for proc in Path('/proc').glob('[0-9]*'):
        try:
            if proc.joinpath('comm').read_text().strip() not in ('hisat2-align-s', 'hisat2-align-l'):
                continue
            sample = (proc/'cwd').resolve(strict=True).relative_to(projects).parts[0]
            if sample not in ('Cycle', 'Mapping'):
                continue
            stat = (proc/'stat').read_text().rsplit(')', 1)[1].split()
            active[sample] = (int(proc.name), int(stat[11])+int(stat[12]))
        except (OSError, ValueError, IndexError):
            continue  # Process ended between samples or belongs to a different run.
    return active


def stop_child(process):
    if process.poll() is None:
        process.terminate()
        try:
            process.wait(timeout=15)
        except subprocess.TimeoutExpired:
            process.kill()
            process.wait()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ('source', 'inventory', 'conda', 'work'):
        parser.add_argument('--'+key, type=Path, required=True)
    args = parser.parse_args()
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=False)
    root, home = work/'installation', work/'common-home'
    root.mkdir()
    shutil.copy2(args.source/'ngsme.sh', root/'ngsme.sh')
    for folder in ('lib', 'docs'):
        shutil.copytree(args.source/folder, root/folder)
    home.mkdir()
    shutil.copy2(args.inventory, home/'tools.tsv')
    inventory = {row[0]: Path(row[-1]) for row in (line.split('\t') for line in args.inventory.read_text().splitlines())}
    pairs = 30000
    ref, mates = make_reads(work, pairs)
    proxy = start_gate(work)
    projects = root/'projects'
    base = dict(reference=str(ref), library='dna', platform='illumina', mode='pe')
    children, evidence = {}, []
    with ExitStack() as stack:
        legacy = stack.enter_context((home/'.mapping-processes.lock').open('a+b'))
        fcntl.flock(legacy, fcntl.LOCK_EX | fcntl.LOCK_NB)
        for name in ('Cycle', 'Mapping'):
            project = projects/name
            raw = project/'FastQ'
            raw.mkdir(parents=True)
            inputs = [raw/p.name for p in mates]
            for dest, src in zip(inputs, mates):
                os.link(src, dest)
            if name == 'Cycle':
                action = '--full-cycle'
                config = dict(base, schema_version='2.0.0', trimmer='cutadapt', mapper='hisat2', caller='freebayes',
                              sample_id=name, bqsr='skip', save_space=True, metadata=dict(study_type='WGS'),
                              resources=dict(cpu=2, memory_mb=3072, max_jobs=1, max_threads=1, minimum_free_mb=32))
            else:
                action = '--map'
                config = dict(base, tool='hisat2', sample_id=name, organism='control', assembly='test',
                              threads=1, parallel_jobs=1, jobs=[dict(r1=str(inputs[0]), r2=str(inputs[1]))])
            path = project/'config.json'
            save(path, config)
            env = dict(os.environ, NGSME_HOME=str(home), NGSME_ANALYZER_PYTHON=sys.executable,
                       NGSME_CONDA_EXE=str(proxy), NGSME_TEST_CONDA=str(args.conda.resolve()), NGSME_TEST_SAMPLE=name)
            log = stack.enter_context((work/(name+'.log')).open('w'))
            child = subprocess.Popen(['bash', str(root/'ngsme.sh'), action, '--project', name, '--config', str(path)],
                                     cwd=root, env=env, stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT)
            children[name] = child
            stack.callback(stop_child, child)
        start = time.monotonic()
        alignment_finished = False
        while any(p.poll() is None for p in children.values()):
            for name, proc in children.items():
                if proc.poll() not in (None, 0):
                    raise RuntimeError(f'{name} exited {proc.returncode}; see {work/(name+".log")}')
            if time.monotonic()-start > 600:
                raise TimeoutError(f'Workflow timed out; evidence in {work}')
            if not alignment_finished:
                active = native_cpu(projects)
                if len(active) == 2:
                    evidence.append((round(time.monotonic()-start, 3), active))
                elif evidence and not active:
                    alignment_finished = True
            time.sleep(.08)
        assert all(proc.returncode == 0 for proc in children.values())
    assert len(evidence) >= 2, 'No overlap of the native HISAT2 processes'
    first, last = evidence[0], evidence[-1]
    for name in children:
        assert first[1][name][0] == last[1][name][0] and first[1][name][1] < last[1][name][1], name
    summary = dict(first_overlap=first, last_overlap=last, cpu_clock_ticks_per_second=os.sysconf('SC_CLK_TCK'),
                   observed_overlap_seconds=round(last[0]-first[0], 3), records={})
    sam = str(inventory['samtools']/'bin/samtools')
    for name in children:
        project = projects/name
        if name == 'Cycle':
            manifest, = project.glob('Results/*/manifest.json')
            result = json.loads(manifest.read_text())
            bam = manifest.parent/result['bam']
            assert result['vcf'] and all((manifest.parent/p).is_file() for p in result['vcf'])
            policy, = project.glob('runs/*/mapping/resource-plan.json')
            limits = json.loads(policy.read_text())
            assert (limits['parallel_jobs'], limits['mapper_threads']) == (1, 1)
        else:
            bam, = project.glob('Mapping/*/combined.bam')
        subprocess.run([sam, 'quickcheck', '-v', str(bam)], check=True)
        count = int(subprocess.check_output([sam, 'view', '-c', '-F', '0x904', str(bam)]))
        header = subprocess.check_output([sam, 'view', '-H', str(bam)], text=True)
        samples = {field[3:] for line in header.splitlines() if line.startswith('@RG\t')
                   for field in line.split('\t') if field.startswith('SM:')}
        assert count == 2*pairs and samples == {name}, (name, count, samples)
        assert not (project/'.ngsme.lock').exists()
        History(project).read(verify=True)
        summary['records'][name] = count
    save(work/'verified.json', summary)
    print(json.dumps(summary, ensure_ascii=False))


if __name__ == '__main__':
    main()
