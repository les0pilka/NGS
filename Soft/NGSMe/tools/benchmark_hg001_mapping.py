"""Run SeqMap and native-BAM NextGenMap on one frozen paired FASTQ sample (Linux).

Run from the NGSMe checkout with PYTHONPATH pointing to that checkout. The
report describes one execution, including reference preprocessing as its own
stage. All mapper calls are real. Their results and logs stay in --work.
"""
import argparse
from contextlib import ExitStack
import gzip
import hashlib
import json
import os
from pathlib import Path
import platform
import resource
import shutil
import signal
import subprocess
import sys
import time
from itertools import islice

from ngsme_history import seqmap_bam as converter
from ngsme_history.io import atomic, digest, encoded


def save(path, value):
    atomic(path, encoded(value, True))


def sample_fastq(r1, r2, directory, count):
    directory.mkdir()
    names = set()
    bases = [0, 0]
    paths = [directory/'R1.fastq.gz', directory/'R2.fastq.gz']
    hashes = [hashlib.sha256(), hashlib.sha256()]
    with ExitStack() as files:
        streams = [files.enter_context(gzip.GzipFile(str(p), 'wb', compresslevel=1, mtime=0)) for p in paths]
        for pair in islice(converter.pairs(r1, r2), count):
            key = converter.pair_key(*pair)
            if key in names:
                raise ValueError(f'Original template name occurs twice; ordinal join required: {key}')
            names.add(key)
            for role, (read, stream) in enumerate(zip(pair, streams)):
                record = f'@{read.header}\n{read.sequence}\n+\n{read.quality}\n'.encode('ascii')
                stream.write(record)
                hashes[role].update(record)
                bases[role] += len(read.sequence)
    if len(names) != count:
        raise ValueError(f'Requested {count} real pairs, obtained {len(names)}')
    return dict(pairs=count, bases=bases, unique_template_names=len(names),
                source=[str(r1), str(r2)], selection='first synchronized pairs in FASTQ order',
                uncompressed_sha256={p.name:h.hexdigest() for p,h in zip(paths,hashes)},
                compressed_sha256={p.name:digest(p) for p in paths})


def mem_available_kib():
    with open('/proc/meminfo') as stream:
        return int(next(s.split()[1] for s in stream if s.startswith('MemAvailable:')))


def process_tree(pid):
    # children can be spawned by any thread and can start a different session.
    found = set()
    todo = [pid]
    while todo:
        current = todo.pop()
        if current in found:
            continue
        found.add(current)
        for file in Path(f'/proc/{current}/task').glob('*/children'):
            try:
                todo.extend(map(int, file.read_text().split()))
            except (FileNotFoundError, ProcessLookupError):
                pass
    return found


def memory_sample(pid):
    rss = pss = 0
    for child in process_tree(pid):
        try:
            with open(f'/proc/{child}/smaps_rollup') as stream:
                for line in stream:
                    if line.startswith('Rss:'):
                        rss += int(line.split()[1])
                    elif line.startswith('Pss:'):
                        pss += int(line.split()[1])
        except (FileNotFoundError, ProcessLookupError):
            pass
    return rss, pss


def stop_tree(proc):
    children = process_tree(proc.pid)
    for pid in children:
        try:
            os.kill(pid, signal.SIGTERM)
        except ProcessLookupError:
            pass
    try:
        proc.wait(timeout=8)
    except subprocess.TimeoutExpired:
        for pid in process_tree(proc.pid):
            try:
                os.kill(pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
        proc.wait()


def measured(work, label, argv, cpus, timeout):
    stage = work/'measurements'/label
    stage.mkdir(parents=True, exist_ok=False)
    usage = stage/'gnu-time.txt'
    argv = list(map(str, argv))
    command = ['/usr/bin/time', '-f', '%U\n%S\n%M\n%e', '-o', str(usage), *argv]
    save(stage/'command.json', dict(argv=argv, cpu_affinity=cpus, timeout_s=timeout))

    def set_limits():
        os.sched_setaffinity(0, cpus)
        resource.setrlimit(resource.RLIMIT_CORE, (0, 0))

    print(f'Starting {label}', flush=True)
    start = time.monotonic()
    peak_rss = peak_pss = samples = 0
    lowest_available = mem_available_kib()
    with (stage/'stdout.log').open('wb') as out, (stage/'stderr.log').open('wb') as err:
        proc = subprocess.Popen(command, stdout=out, stderr=err, cwd=work,
                                preexec_fn=set_limits, start_new_session=True)
        try:
            while proc.poll() is None:
                rss, pss = memory_sample(proc.pid)
                peak_rss = max(peak_rss, rss)
                peak_pss = max(peak_pss, pss)
                samples += 1
                available = mem_available_kib()
                lowest_available = min(lowest_available, available)
                if available < 1536*1024:
                    raise RuntimeError('Available WSL memory fell below 1.5 GiB')
                if time.monotonic()-start > timeout:
                    raise TimeoutError(label)
                try:
                    proc.wait(timeout=0.2)
                except subprocess.TimeoutExpired:
                    pass
        except BaseException:
            stop_tree(proc)
            raise
    elapsed = time.monotonic()-start
    data = dict(label=label, exit=proc.returncode, wall_s=elapsed,
                sampled_peak_tree_rss_kib=peak_rss, sampled_peak_tree_pss_kib=peak_pss,
                min_system_mem_available_kib=lowest_available, samples=samples)
    if usage.exists():
        fields = usage.read_text().splitlines()[-4:]
        if len(fields) == 4:
            data.update(cpu_user_s=float(fields[0]), cpu_system_s=float(fields[1]),
                        max_single_process_rss_kib=int(fields[2]), gnu_wall_s=float(fields[3]))
    save(stage/'result.json', data)
    print(json.dumps(data), flush=True)
    if proc.returncode:
        raise RuntimeError(f'{label} failed ({proc.returncode}), see {stage}')
    return data


def two_cores():
    topology = set()
    chosen = []
    available = sorted(os.sched_getaffinity(0))
    for cpu in available:
        siblings = Path(f'/sys/devices/system/cpu/cpu{cpu}/topology/thread_siblings_list')
        group = siblings.read_text().strip() if siblings.exists() else cpu
        if group not in topology:
            topology.add(group)
            chosen.append(cpu)
        if len(chosen) == 2:
            break
    return chosen if len(chosen) == 2 else available[:2]


def run(args):
    if not 1 <= args.pairs <= 100000 or args.timeout <= 0:
        raise ValueError('Use 1..100000 pairs and a positive stage timeout')
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=False)
    reference = args.reference.resolve(strict=True)
    seqmap, ngm, samtools = (p.resolve(strict=True) for p in (args.seqmap, args.ngm, args.samtools))
    cpus = two_cores()
    common = work/'reads'
    selection = sample_fastq(args.r1.resolve(), args.r2.resolve(), common, args.pairs)
    reference_hash = digest(reference)
    if args.reference_sha256 and reference_hash != args.reference_sha256:
        raise ValueError('Reference digest differs from expected GRCh38')
    state = dict(status='running', selection=selection, reference=str(reference), reference_sha256=reference_hash,
                 cpu_affinity=cpus, kernel=platform.release(), python=sys.version, tools={}, stages=[],
                 measurement='wall includes startup and waiting; aggregate sampled RSS/PSS of command and all descendants including GNU time; sampler excluded; samples about every 0.2 s; max_single_process_rss_kib from GNU time',
                 order='Shared FASTQ preparation and reference fingerprint outside timing. Sequential stages, reference cache warmed by fingerprint. Fresh NGM index measured separately.')
    for name, binary in [('seqmap',seqmap), ('nextgenmap',ngm), ('samtools',samtools)]:
        meta = sorted(binary.parent.parent.glob(f'conda-meta/{name}-[0-9]*.json'))
        state['tools'][name] = dict(path=str(binary), sha256=digest(binary), conda_packages=[p.stem for p in meta])
    save(work/'benchmark.json', state)

    def stage(label, argv):
        result = measured(work, label, argv, cpus, args.timeout)
        state['stages'].append(result)
        save(work/'benchmark.json', state)

    r1, r2 = common/'R1.fastq.gz', common/'R2.fastq.gz'
    try:
        stage('seqmap-paired-pipeline', [sys.executable, '-m', 'ngsme_history.seqmap_bam',
              '--r1', r1, '--r2', r2, '--reference', reference, '--output-dir', work/'seqmap',
              '--sample-id', 'HG001', '--library-id', 'RM8398-U0a', '--dataset-id','HG001-L001-001',
              '--read-group','H814YADXX.L001','--seqmap',seqmap,'--samtools',samtools,
              '--max-pairs', str(args.pairs), '--processes','2','--mismatches','2','--indels','0',
              '--seqmap-memory-mb','512','--sort-memory-mb','128','--timeout',str(args.timeout)])
        index_dir = work/'nextgenmap-index'
        index_dir.mkdir()
        ngm_ref = index_dir/'reference.fa'
        ngm_ref.symlink_to(reference)
        # With no reads NGM creates its reusable CPU lookup files alongside FASTA.
        stage('nextgenmap-build-index', [ngm, '-r', ngm_ref, '-t','2'])
        index = {p.name:p.stat().st_size for p in index_dir.iterdir() if not p.is_symlink() and p.is_file()}
        if not index:
            raise RuntimeError('NGM did not create an index')
        state['nextgenmap_index_bytes'] = index
        other = work/'nextgenmap'
        other.mkdir()
        raw = other/'native.bam'
        final = other/'alignments.bam'
        stage('nextgenmap-native-bam', [ngm, '-r', ngm_ref, '-1', r1, '-2', r2, '-b','-o',raw,
              '-t','2','--rg-id','H814YADXX.L001','--rg-sm','HG001','--rg-lb','RM8398-U0a',
              '--rg-pl','ILLUMINA'])
        with gzip.open(raw, 'rb') as stream:
            if stream.read(4) != b'BAM\x01':
                raise ValueError('NGM native output is not BAM')
        stage('nextgenmap-coordinate-sort', [samtools,'sort','-@','0','-m','128M','-l','1',
              '-T',other/'sort-tmp','-o',final,raw])
        stage('nextgenmap-index-bam', [samtools,'index','-b',final])
        stage('nextgenmap-quickcheck', [samtools,'quickcheck','-v',raw,final])
        for role in ('seqmap','nextgenmap'):
            bam = work/role/'alignments.bam'
            state.setdefault('artifacts',{})[role] = {p.name:dict(bytes=p.stat().st_size,sha256=digest(p))
                                                       for p in (bam,Path(str(bam)+'.bai'))}
        if digest(reference) != reference_hash:
            raise RuntimeError('Reference changed during benchmark')
        for name, sha in selection['compressed_sha256'].items():
            if digest(common/name) != sha:
                raise RuntimeError('Shared input changed during benchmark')
        state['status'] = 'succeeded'
    except BaseException as error:
        state.update(status='failed', error=str(error))
        raise
    finally:
        save(work/'benchmark.json', state)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ('work','reference','r1','r2','seqmap','ngm','samtools'):
        parser.add_argument('--'+field, type=Path, required=True)
    parser.add_argument('--reference-sha256')
    parser.add_argument('--pairs', type=int, default=10_000)
    parser.add_argument('--timeout', type=int, default=5400)
    run(parser.parse_args())
