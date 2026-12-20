"""One CPU MapMe per bounded manifest. Provisional lane work stays private until join."""
from collections import Counter, defaultdict, deque
from concurrent.futures import ThreadPoolExecutor, wait
from contextlib import contextmanager
import hashlib
import os
from pathlib import Path
import re
import shutil
from threading import Event, Thread
from time import monotonic

from . import mapme_adapter as native
from .io import atomic, digest, encoded, read_json
from .validation import require
from .mapme_sort import SortControl

JOURNAL = 'mapme-groups.json'
MAX_LANES = 32
MIB = 1024 ** 2
# The producer can close the whole manifest while SAMtools is still working on
# its first lane. Bound that backlog in auto mode, even on a large filesystem.
AUTO_BAM_BYTES = 8 * 1024 * MIB
WORK_COPIES = 4
QUALITY = ('mapped', 'unmapped', 'mapped_mapq0', 'mapped_ge20', 'mapped_ge30')
IDENTITY = ('policy', 'model_id', 'model_sha256', 'reference_binding', 'reference_identity')


def options(cfg, mapper, base, *, job_count=None, parallel_jobs=1):
    result = _options(cfg, mapper, base, job_count=job_count, parallel_jobs=parallel_jobs)
    if 'mapme_dynamic_threads' in cfg:
        require('mapme_group_size' in result and type(cfg['mapme_dynamic_threads']) is bool,
                'mapme_dynamic_threads требует логическое значение и группировку MapMe')
        result['mapme_dynamic_threads'] = cfg['mapme_dynamic_threads']
    return result


def _options(cfg, mapper, base, *, job_count, parallel_jobs):
    """Resolve defaults only for new configurations, never for an existing plan."""
    if not {'mapme_group_size', 'mapme_resume_from'}.intersection(cfg):
        if mapper == 'mapme' and job_count is not None and job_count > 1 and parallel_jobs == 1:
            return dict(mapme_group_size='auto')
        return {}
    require(mapper == 'mapme', 'Группировка дорожек поддерживается только для MapMe')
    size = cfg.get('mapme_group_size')
    if job_count is not None and size == 'off':
        require('mapme_resume_from' not in cfg, 'mapme_resume_from несовместим с mapme_group_size=off')
        return {}  # The absence of a group size in a frozen plan selects individual processes.
    require(size == 'auto' or type(size) is int and 1 <= size <= MAX_LANES,
            'mapme_group_size должен быть auto, off или целым числом от 1 до 32')
    result = dict(mapme_group_size=size)
    if 'mapme_resume_from' in cfg:
        source = cfg['mapme_resume_from']
        require(isinstance(source, str) and source.strip(), 'Ожидается каталог предыдущей попытки MapMe')
        path = (Path(base)/Path(source).expanduser()).resolve()
        _resume_log(path)
        result['mapme_resume_from'] = str(path)
    return result


def _regular(path):
    require(path.resolve() == path and path.is_file(), f'MapMe: нет обычного файла {path}')
    return path


def _resume_log(previous):
    """Fail at configuration time and recheck before passing paths to MapMe."""
    log = read_json(_regular(previous/JOURNAL))
    require(isinstance(log, dict) and log.get('schema_version') == 1 and isinstance(log.get('groups'), list)
            and isinstance(log.get('mapme_version'), str),
            'Несовместимый журнал групп MapMe')
    version = log.get('mapme_version')
    require(version == native.VERSION,
            f'Контрольные точки MapMe {version} несовместимы с MapMe {native.VERSION}. '
            'Уберите mapme_resume_from и запустите картирование заново в новом каталоге.')
    return log


def _previous(root, source):
    if not source:
        return {}
    previous = Path(source).resolve()
    require(previous != root and previous not in root.parents and root not in previous.parents,
            'Для повторного запуска нужен новый отдельный каталог')
    log = _resume_log(previous)
    result = {}
    for i, entry in enumerate(log['groups'], 1):
        key = f'G{i:04}'
        require(isinstance(entry, dict) and entry.get('id') == key and isinstance(entry.get('lanes'), list)
                and 1 <= len(entry['lanes']) <= MAX_LANES
                and all(isinstance(s, str) and re.fullmatch(r'J[0-9]{4,}', s) for s in entry['lanes']),
                'Неверное описание группы в предыдущем журнале MapMe')
        out = previous/'groups'/key/'work'/native.OUTPUT
        if (out/'run.json').exists():
            _regular(out/'run.json')
            result[tuple(entry['lanes'])] = out
    return result


def _estimated_bytes(lane):
    # Reserve space for native BAM, sorting runs, sorted lane and merged output.
    size = sum(Path(lane[k]).stat().st_size for k in ('r1', 'r2'))
    return WORK_COPIES * max(MIB, size, lane['reads'] * 256)


def schedule(lanes, size, memory_mb, sort_mb, threads, free, previous=()):
    require(type(threads) is int and threads > 0 and memory_mb > 272 and memory_mb >= sort_mb + 128,
            'Недостаточно потоков или памяти для MapMe и сортировки')
    cap = MAX_LANES if size == 'auto' else size
    require(type(cap) is int and 1 <= cap <= MAX_LANES, 'Некорректный размер группы MapMe')
    # This is an upper bound on work kept together, not a RAM charge per FASTQ.
    cap = min(cap, max(1, memory_mb // 256))
    # A single large lane may exceed this target, but never the actual free space.
    target = min(free, WORK_COPIES * AUTO_BAM_BYTES) if size == 'auto' else free
    # Keep old group starts when the budget grows. A reduced budget may
    # split a group, but its matching prefix still has the original ordinals.
    starts = {ids[0] for ids in previous}
    chunks = []
    cost = 0
    for lane in lanes:
        estimate = _estimated_bytes(lane)
        require(estimate <= free, f"Недостаточно места для дорожки {lane['id']} MapMe")
        if not chunks or lane['id'] in starts or len(chunks[-1]) == cap or cost + estimate > target:
            chunks.append([])
            cost = 0
        chunks[-1].append(lane)
        cost += estimate
    return chunks


def _identity(lane):
    return dict(input_set_id=lane['id'], read_group_id=lane['id'],
                sample_id=lane['sample_id'], library_id=lane['library_id'])


def _metrics(stats, pairs):
    require(isinstance(stats, dict) and all(type(stats.get(k)) is int and stats[k] >= 0 for k in QUALITY),
            'MapMe: неверные счётчики MAPQ дорожки')
    hist, reasons = stats.get('histogram'), stats.get('zero_reasons')
    require(isinstance(hist, list) and len(hist) == 41 and all(type(n) is int and n >= 0 for n in hist)
            and sum(hist) == pairs * 2 == stats['mapped'] + stats['unmapped']
            and hist[0] - stats['unmapped'] == stats['mapped_mapq0']
            and sum(hist[20:]) == stats['mapped_ge20'] and sum(hist[30:]) == stats['mapped_ge30']
            and isinstance(reasons, dict) and all(type(n) is int and n >= 0 for n in reasons.values())
            and sum(reasons.values()) == hist[0], 'MapMe: некорректная гистограмма или причины нулевого MAPQ')
    return dict(version=native.VERSION, mapq_policy='calibrated', pairs_read=pairs, mapped_reads=stats['mapped'],
                model_id=native.MODEL_ID, model_sha256=native.MODEL_SHA256, reference_sha256=native.REFERENCE_SHA256,
                mapped_mapq0=stats['mapped_mapq0'], mapped_ge20=stats['mapped_ge20'], mapped_ge30=stats['mapped_ge30'],
                gpu_used=False, accelerator='cpu', summary=native.SUMMARY)


def _checkpoint(out, lane, ordinal):
    stamp = _regular(out/'checkpoints'/f'{ordinal:06}.json')
    record = read_json(stamp)
    relative = f'alignments/{ordinal:06}.bam'
    require(isinstance(record, dict) and record.get('schema_version') == 1 and record.get('run_id')
            and record.get('bam') == relative and all(record.get(k) == v for k, v in _identity(lane).items())
            and type(record.get('pairs_read')) is int and 2 * record['pairs_read'] == lane['reads']
            and type(record.get('reused')) is bool, 'MapMe: неверная контрольная точка ' + lane['id'])
    proof = record.get('provenance', {})
    data = {k: v for k, v in record.items() if k != 'checkpoint_sha256'}
    require(record.get('status') == 'completed' and record.get('termination_reason') == 'eof'
            and record.get('input_fully_read') is True
            and proof.get('mapme_version') == native.VERSION
            and proof.get('mapq_model_sha256') == native.MODEL_SHA256
            and proof.get('reference_sha256') == native.REFERENCE_SHA256
            and hashlib.sha256(encoded(data).rstrip(b'\n')).hexdigest() == record.get('checkpoint_sha256'),
            'MapMe: повреждена контрольная точка ' + lane['id'])
    metrics = _metrics(record.get('mapq'), record['pairs_read'])
    bam = _regular(out/relative)
    require(digest(bam) == record.get('bam_sha256'), 'MapMe: не совпадает SHA-256 BAM ' + lane['id'])
    return record, bam, metrics


def _aggregate(report, rows):
    stats = report['mapq']
    pairs = sum(r['pairs_read'] for r in rows)
    _metrics(stats, pairs)
    reasons = Counter()
    for row in rows:
        reasons.update(row['mapq']['zero_reasons'])
    require(all(stats[k] == sum(r['mapq'][k] for r in rows) for k in QUALITY)
            and stats['histogram'] == [sum(col) for col in zip(*(r['mapq']['histogram'] for r in rows))]
            and Counter(stats['zero_reasons']) == reasons
            and report['counters'].get('mapped_reads') == stats['mapped']
            and report['counters'].get('bam_records_written') == pairs * 2,
            'MapMe: сумма показателей дорожек расходится с отчётом')
    return pairs


def _confirm(work, group, records):
    state = read_json(_regular(work/native.RUN))
    summary = read_json(_regular(work/native.SUMMARY))
    require(state.get('status') == summary.get('status') == 'completed'
            and summary.get('input_fully_read') is True and state.get('run_id') == summary.get('run_id')
            and summary.get('gpu_used') is False and summary['config'].get('qname_policy') == 'source'
            and summary['counters'].get('index_load_count') == summary['mapq'].get('model_load_count') == 1, 'MapMe: группа не завершена или изменён профиль')
    rows = summary.get('input_sets')
    require(isinstance(rows, list) and len(rows) == len(group) == len(records),
            'MapMe: неполный список дорожек')
    by_sample = defaultdict(list)
    for lane, row, record in zip(group, rows, records):
        require(record['run_id'] == state['run_id']
                and all(row.get(k) == v for k, v in _identity(lane).items())
                and all(row.get(k) == str(Path(lane[k]).resolve(strict=True)) for k in ('r1', 'r2'))
                and row.get('status') == row.get('bam_status') == 'completed'
                and row.get('termination_reason') == 'eof' and row.get('input_fully_read') is True
                and row.get('reused') is record['reused']
                and row.get('bam') == record['bam'] and row.get('pairs_read') == record['pairs_read']
                and row.get('mapq') == record['mapq'] and row['counters']['mapped_reads'] == row['mapq']['mapped']
                and row['counters']['bam_records_written'] == lane['reads'],
                'MapMe: дорожка не соответствует контрольной точке ' + lane['id'])
        by_sample[lane['sample_id']].append(row)
    samples = summary['samples']
    require(len(samples) == len(by_sample) and {s['sample_id'] for s in samples} == set(by_sample),
            'MapMe: нарушена привязка дорожек к образцам')
    for sample in samples:
        _aggregate(sample, by_sample[sample['sample_id']])
    pairs = _aggregate(summary, rows)
    native.check_calibration(native.mapping_quality(summary, pairs, summary['mapq']['mapped']))
    reused = [r for r in records if r['reused']]
    reused_pairs = sum(r['pairs_read'] for r in reused)
    counts = dict(lanes_reused=len(reused), lanes_mapped=len(group) - len(reused),
                  pairs_reused=reused_pairs, pairs_mapped=pairs - reused_pairs)
    require(all(summary['lane_checkpoints'].get(k) == v for k, v in counts.items()),
            'MapMe: неверное число восстановленных дорожек или пар')
    return summary, counts


def _project(work, group, summary, name):
    sha = digest(work/native.SUMMARY)
    for i, (lane, row) in enumerate(zip(group, summary['input_sets']), 1):
        source = dict(group=name, lane=lane['id'], ordinal=i, summary_sha256=sha,
                      row_sha256=hashlib.sha256(encoded(row)).hexdigest())
        state = dict(status='completed', run_id=summary['run_id'], group_source=source)
        report = dict(state, input_sets=[row], input_fully_read=True, config=dict(mapme_version=native.VERSION),
                      acceleration=summary['acceleration'], gpu_used=False, mapq_policy='calibrated',
                      mapq_calibrated=True, mapq={**{k: summary['mapq'][k] for k in IDENTITY}, **row['mapq']})
        dest = Path(lane['work'])
        atomic(dest/native.SUMMARY, encoded(report, True))
        atomic(dest/native.RUN, encoded(state, True))


def _command(work, group, settings, tools, reference, index, previous, entry):
    from . import mapping
    for directory in ('inputs', 'index', 'logs'):
        (work/directory).mkdir(parents=True)
    (work/'inputs/reference.fa').symlink_to(reference)
    (work/native.INDEX).symlink_to(index, target_is_directory=True)
    native.write_rows(work, [native.manifest_row(Path(lane['r1']).resolve(strict=True),
                                                 Path(lane['r2']).resolve(strict=True), lane['sample_id'],
                                                 lane['library_id'], lane['id']) for lane in group])
    config = dict(settings, tool='mapme', mode='pe', threads=entry['mapper_threads'],
                  mapme_memory_mb=entry['mapper_memory_mb'], sort_memory_mb=entry['sort_memory_mb'])
    cmd = next(c for c in mapping.commands(config, work, tools) if c['label'] == 'map')
    cmd['lane_ids'] = entry['lanes']
    cmd['group'] = {key: entry[key] for key in
                    ('id', 'lanes', 'mapper_threads', 'mapper_memory_mb', 'overlap', 'pipeline_threads', 'estimated_disk_bytes', 'dynamic_threads')}
    cmd['argv'].extend(['--lane-checkpoints', '--diagnostic-pairs', '0'])
    cmd['expected'].extend(str(work/native.OUTPUT/f'alignments/{i:06}.bam') for i in range(2, len(group)+1))
    ids = tuple(entry['lanes'])
    prior = next((path for old, path in previous.items() if old[:len(ids)] == ids), None)
    if prior:
        cmd['argv'].extend(['--resume-from', str(prior)])
        entry['resume_from'] = str(prior)
    return cmd


def group_message(group):
    sorting = (f"параллельная сортировка, потоков {group['pipeline_threads']}" if group['overlap']
               else 'сортировка после картирования группы')
    if group.get('dynamic_threads'):
        sorting += f", лимит MapMe при сортировке {group['mapper_threads'] - group['pipeline_threads']}"
    return (f"MapMe {group['id']} · дорожек {len(group['lanes'])}, потоков MapMe {group['mapper_threads']}, "
            f"лимит RAM {group['mapper_memory_mb']} МиБ · {sorting}")


def _sample_usage(root, log):
    """Sample this process tree and allocated blocks, excluding the shared index and FASTA."""
    from . import monitor_sample
    data = log['sampled_usage'].copy()
    try:
        files = monitor_sample.inventory([root/name for name in ('groups', 'jobs', 'merges')], None)
        unique = {v[:2]: v[3] for v in files.values()}
        data['work_bytes'] = max(data.get('work_bytes', 0), sum(unique.values()))
        processes = monitor_sample.tree(os.getpid(), None, {})
        if processes:
            rss = sum(max(0, row[2]) * monitor_sample.PAGE for row in processes.values())
            data['tree_rss_bytes'] = max(data.get('tree_rss_bytes', 0), rss)
            swap = 0
            for pid in processes:
                with open(f'/proc/{pid}/status', 'rb') as stream:
                    swap += next((int(line.split()[1]) * 1024 for line in stream if line.startswith(b'VmSwap:')), 0)
            data['tree_swap_bytes'] = max(data.get('tree_swap_bytes', 0), swap)
            data['samples'] += 1
    except (OSError, ValueError, IndexError):
        # A short-lived worker may disappear between the process list and its status file.
        data['partial_samples'] += 1
    log['sampled_usage'] = data


@contextmanager
def _watch_disk(root, reserve, log, stop):
    """Keep sampling while the consumer hashes or sorts a large BAM."""
    done, failures = Event(), []

    def monitor():
        try:
            next_usage = 0
            while not done.wait(0.5):
                free = shutil.disk_usage(root).free
                log['disk_free_min'] = min(log['disk_free_min'], free)
                require(free > reserve, 'Исчерпан резерв дискового пространства MapMe')
                if monotonic() >= next_usage:
                    _sample_usage(root, log)
                    next_usage = monotonic() + 2
        except Exception as exc:
            failures.append(exc)
            stop()

    thread = Thread(target=monitor, name='mapme-disk')
    thread.start()
    try:
        yield
    finally:
        done.set()
        thread.join()
        if failures:
            raise failures[0]


def execute(root, lanes, settings, tools, reference, index, *, group_size, resume_from,
            memory_mb, sort_memory_mb, threads, minimum_free_mb, run_map, process_lane, check, stop, pipeline_threads=2):
    """Return verified results in manifest order. Every retry has a new work tree."""
    root = Path(root).resolve()
    reference, index = Path(reference).resolve(), Path(index).resolve()
    native.check_plan_version(tools)
    require(root.is_dir() and lanes and not (root/JOURNAL).exists() and not (root/'groups').exists(),
            'Ожидается новый рабочий каталог группы MapMe')
    require(len({v['id'] for v in lanes}) == len(lanes)
            and all(re.fullmatch(r'J[0-9]{4,}', v['id']) and root in Path(v['work']).resolve().parents
                    and type(v['reads']) is int and v['reads'] >= 0 and v['reads'] % 2 == 0
                    and all(Path(v[k]).is_absolute() for k in ('r1', 'r2')) for v in lanes),
            'Нарушена привязка дорожек MapMe')
    previous = _previous(root, resume_from)
    check()
    native.check_reference_sha256(settings.get('verified_reference_sha256') or digest(reference))
    require(index.is_dir() and reference.is_file(), 'MapMe: недоступен индекс или референс')
    started = monotonic()
    free = shutil.disk_usage(root).free
    reserve = minimum_free_mb * MIB
    log = dict(schema_version=1, mapme_version=native.VERSION, status='running', groups=[],
               group_size=group_size, memory_mb=memory_mb, threads=threads, disk_free_start=free,
               disk_free_min=free, disk_reserve_bytes=reserve, lanes_total=len(lanes),
               sampled_usage=dict(samples=0, partial_samples=0))
    if group_size == 'auto':
        log['auto_bam_target_bytes'] = AUTO_BAM_BYTES
    journal = root/JOURNAL

    def save():
        log['seconds'] = round(monotonic() - started, 6)
        atomic(journal, encoded(log, True))

    def space():
        check()
        current = shutil.disk_usage(root).free
        log['disk_free_min'] = min(log['disk_free_min'], current)
        require(current > reserve, 'Исчерпан резерв дискового пространства MapMe')
        return current - reserve

    save()
    result = []
    try:
        chunks = deque(schedule(lanes, group_size, memory_mb, sort_memory_mb, threads, space(), previous))
        while chunks:
            group = chunks.popleft()
            name = f'G{len(log["groups"])+1:04}'
            work = root/'groups'/name/'work'
            out = work/native.OUTPUT
            estimated = sum(_estimated_bytes(lane) for lane in group)
            available = space()
            if estimated > available:
                # Earlier groups keep their checkpoints for recovery. Re-evaluate
                # this still-unstarted manifest against the remaining disk budget.
                group, *later = schedule(group, group_size, memory_mb, sort_memory_mb, threads, available, previous)
                chunks.extendleft(reversed(later))
                estimated = sum(_estimated_bytes(lane) for lane in group)
                require(space() >= estimated, f'Недостаточно свободного места для группы MapMe {name}')
            sort_reserve = sort_memory_mb + 128
            # addreplacerg | sort, or view | namespace_records | sort in batch mode.
            overlap = len(group) > 1 and threads > pipeline_threads and memory_mb - sort_reserve >= 512
            dynamic = overlap and settings.get('mapme_dynamic_threads') is True
            entry = dict(id=name, dynamic_threads=dynamic, lanes=[lane['id'] for lane in group], status='running', overlap=overlap,
                         estimated_disk_bytes=estimated, mapper_threads=threads - (pipeline_threads if overlap and not dynamic else 0),
                         pipeline_threads=pipeline_threads,
                         mapper_memory_mb=memory_mb - (sort_reserve if overlap else 0),
                         sort_memory_mb=sort_memory_mb, checkpoints=[])
            log['groups'].append(entry)
            group_start = monotonic()
            records = []
            with SortControl(entry, space) as control, _watch_disk(root, reserve, log, stop), ThreadPoolExecutor(max_workers=1) as pool:
                cmd = _command(work, group, settings, tools, reference, index, previous, entry)
                if control.path:
                    cmd['argv'].extend(['--sort-control', control.path, '--sort-reserve', str(pipeline_threads)])
                save()
                future = pool.submit(run_map, work, cmd)
                try:
                    for ordinal, lane in enumerate(group, 1):
                        stamp = out/'checkpoints'/f'{ordinal:06}.json'
                        while not future.done() and not (overlap and stamp.exists()):
                            space()
                            wait([future], timeout=0.1)
                        if future.done():
                            future.result()
                        space()
                        record, bam, metrics = _checkpoint(out, lane, ordinal)
                        records.append(record)
                        # The runner may still be checking the private index or
                        # waiting for Conda after MapMe has already finished.
                        running = not future.done() and read_json(_regular(work/native.RUN)).get('status') == 'running'
                        timing = dict(lane=lane['id'], reused=record['reused'], bam_bytes=bam.stat().st_size,
                                      bam_sha256=record['bam_sha256'], pairs=record['pairs_read'],
                                      ready_s=round(monotonic() - group_start, 6), mapper_running=running)
                        entry['checkpoints'].append(timing)
                        save()
                        if control.path:
                            lane = dict(lane, sort_permit=lambda t=timing: control.permit(future, t))
                        result.append(process_lane(lane, bam, metrics))
                        timing['processed_s'] = round(monotonic() - group_start, 6)
                        space()
                    while not future.done():
                        space()
                        wait([future], timeout=0.1)
                    future.result()
                except BaseException:
                    # Request termination before joining a producer blocked on a failed consumer.
                    stop()
                    raise
            _sample_usage(root, log)
            summary, counts = _confirm(work, group, records)
            _project(work, group, summary, name)
            entry.update(counts, status='completed', run_id=summary['run_id'],
                         seconds=round(monotonic() - group_start, 6),
                         model_load_count=summary['mapq']['model_load_count'],
                         index_load_count=summary['counters']['index_load_count'])
            save()
        space()
        log.update(status='completed', lanes_reused=sum(g['lanes_reused'] for g in log['groups']),
                   lanes_mapped=sum(g['lanes_mapped'] for g in log['groups']))
        save()
        return result
    except BaseException:
        log['status'] = 'failed'
        for entry in log['groups']:
            if entry['status'] == 'running':
                entry['status'] = 'failed'
        save()
        raise


def cleanup(root):
    """Retire only completed native BAMs in this run. Leave the audit trail intact."""
    root = Path(root).resolve()
    log = read_json(_regular(root/JOURNAL))
    require(log.get('status') == 'completed' and log.get('schema_version') == 1
            and log.get('mapme_version') == native.VERSION,
            'Нельзя удалить BAM незавершённых групп или другой версии MapMe')
    paths = []
    for i, entry in enumerate(log['groups'], 1):
        group = f'G{i:04}'
        require(entry.get('id') == group and entry.get('status') == 'completed'
                and 1 <= len(entry['lanes']) <= MAX_LANES, 'Неизвестная группа MapMe')
        for j in range(1, len(entry['lanes']) + 1):
            path = root/'groups'/group/'work'/native.OUTPUT/f'alignments/{j:06}.bam'
            if path.exists() or path.is_symlink():
                paths.append(_regular(path))
    for path in paths:
        path.unlink()
