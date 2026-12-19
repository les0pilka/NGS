"""CPU/RAM planning and admission for mapping jobs and quality-stage JVMs.

All *_mb values in existing plans are MiB. A policy is a serializable estimate,
not an OS-enforced limit. Swap is diagnostic only. Only active reservations
are mutable, and their ownership is confined to a single run.
"""
from contextlib import contextmanager
import math
import os
from pathlib import Path
import threading

from .validation import HistoryError, require

MIB = 1 << 20
MODEL = 'ngsme.resources.v1'
# Preferred threads, reference expansion, fixed overhead in MiB. GEM3 uses
# its actual index after construction. MapMe owns its adaptive native budget.
PROFILES = {
    'seqmap': (2, 0.05, 384), 'minimap2': (4, 2.5, 300), 'bwa': (4, 1.4, 256),
    'hisat2': (4, 1.5, 300), 'hisat-3n': (4, 3.0, 400), 'gem3-mapper': (4, 4.5, 512),
    'dragmap': (8, 8.0, 512), 'nextgenmap': (4, 3.0, 384), 'graphmap': (4, 5.0, 512),
    'mapme': (64, 0, 0),
}
_LIMITS = {'cpu', 'memory_mb', 'max_jobs', 'max_threads', 'sort_memory_mb',
           'minimum_free_mb', 'seqmap_memory_mb'}


class ResourceError(HistoryError):
    """A rejected proposal, including the evidence needed to diagnose it."""
    def __init__(self, message, **evidence):
        super().__init__(message)
        self.evidence = evidence


def _ancestors():
    root = Path('/sys/fs/cgroup')
    membership = Path('/proc/self/cgroup')
    if not membership.is_file():
        return
    for line in membership.read_text().splitlines():
        if line.startswith('0::'):
            relative = Path(line[3:].lstrip('/'))
            require('..' not in relative.parts, 'Не удалось безопасно определить cgroup')
            current = root / relative
            while True:
                yield current
                if current == root:
                    return
                current = current.parent


def cpu_limit():
    count = len(os.sched_getaffinity(0)) if hasattr(os, 'sched_getaffinity') else os.cpu_count() or 1
    for parent in _ancestors():
        try:
            quota, period = (parent/'cpu.max').read_text().split()
        except FileNotFoundError:
            continue
        if quota != 'max':
            count = min(count, max(1, int(quota) // int(period)))
    return count


def snapshot():
    """Bound host headroom by every finite ancestor, including nested WSL cgroups."""
    try:
        fields = dict(line.split(':', 1) for line in Path('/proc/meminfo').read_text().splitlines())
        available = int(fields['MemAvailable'].split()[0]) * 1024
        data = dict(mem_available_bytes=available, cgroup_limits=[], oom_kill=None)
        for key in ('SwapFree', 'SwapTotal'):
            try:
                amount = int(fields[key].split()[0]) * 1024
            except (KeyError, ValueError, IndexError):
                amount = None
            data['swap_' + key[4:].lower() + '_bytes'] = amount
        for depth, group in enumerate(_ancestors()):
            if depth == 0:
                try:
                    events = dict(row.split() for row in (group/'memory.events').read_text().splitlines())
                    data['oom_kill'] = int(events['oom_kill'])
                except (OSError, ValueError, KeyError):
                    pass  # A diagnostic counter must not disable admission.
            try:
                limit = (group/'memory.max').read_text().strip()
            except FileNotFoundError:
                continue  # v2 root or a hierarchy without a memory controller.
            if limit != 'max':
                used = int((group/'memory.current').read_text())
                available = min(available, max(0, int(limit) - used))
                data['cgroup_limits'].append(dict(path=str(group), limit_bytes=int(limit), used_bytes=used))
        data['effective_available_bytes'] = available
        return data
    except (OSError, KeyError, IndexError, ValueError) as exc:
        raise HistoryError(f'Не удалось измерить доступную RAM Linux/cgroup: {exc}') from exc


def memory_available_bytes():
    data = snapshot()
    return data['effective_available_bytes'], data


def _positive(value, name, low=1, high=2**30):
    require(type(value) is int and low <= value <= high, f'{name}: нужно целое число {low}–{high}')
    return value


def _green_reserve(ram):
    return max(512, ram // 5)


def _yellow_reserve(ram):
    return max(512, min(1024, ram // 20))


def memory_decision(ram, required):
    """Compare the remaining MiB with both reserves. Both boundaries are inclusive."""
    require(type(ram) is int and ram >= 0 and type(required) is int and required >= 0,
            'Недопустимый объём RAM')
    green, yellow = _green_reserve(ram), _yellow_reserve(ram)
    remaining = ram - required
    warning = None
    if remaining >= green:
        level = 'green'
    elif remaining >= yellow:
        level = 'yellow'
        warning = (f'ВНИМАНИЕ! Жёлтая зона. Резерв RAM {yellow} МиБ вместо {green} МиБ. '
                   'Возможна ошибка из-за нехватки памяти (OOM).')
    else:
        level = 'blocked'
    return dict(memory_mb=ram, required_mb=required, memory_level=level,
                green_reserve_mb=green, yellow_reserve_mb=yellow,
                system_reserve_mb=green if level == 'green' else yellow,
                memory_warning=warning)


def _minimum(required):
    # Start at the lower bound and include the reserve for each new total.
    # The yellow reserve is monotone and capped, so this finds the first feasible MiB.
    total = required
    while True:
        updated = required + _yellow_reserve(total)
        if updated == total:
            return total
        total = updated


def _shortfall(label, ram, required, **evidence):
    minimum = _minimum(required)
    message = (f'Недостаточно доступной RAM для {label}. Доступно {ram} МиБ. '
               f'Оценка пика без резерва ОС — {required} МиБ. '
               f'С минимальным резервом нужно не менее {minimum} МиБ. Не хватает {minimum - ram} МиБ.')
    evidence.update(memory_decision(ram, required))
    return ResourceError(message, minimum_memory_mb=minimum, missing_memory_mb=minimum - ram,
                         **evidence)


def java_memory(tool, ram, **evidence):
    """Check the same JVM budget at full-cycle preflight and at launch."""
    require(tool in ('qualimap', 'picard', 'gatk4'), 'Нет профиля Java для ' + str(tool))
    require(type(ram) is int and ram >= 0, 'Недопустимый объём RAM')
    # Keep the target in yellow. Only trim it to protect the mandatory OS
    # reserve and native JVM memory. Charge at least the minimum viable heap.
    native = max(512, (ram + 9) // 10)
    heap = max(512, min(ram * 65 // 100, ram - native - _yellow_reserve(ram)))
    result = dict(resource_model=MODEL, tool=tool, heap_mb=heap, native_reserve_mb=native, **evidence)
    decision = memory_decision(ram, heap + native)
    if decision['memory_level'] == 'blocked':
        label = f'{tool} (Java heap {heap} МиБ, вне heap {native} МиБ)'
        raise _shortfall(label, ram, heap + native, **result)
    return dict(result, **decision)


def java_policy(tool, *, memory_mb=None, threads=None):
    """Size a single JVM from live headroom within the approved RAM and CPU limits."""
    if memory_mb is not None:
        _positive(memory_mb, 'memory_mb')
    if threads is not None:
        _positive(threads, 'threads')
    available, source = memory_available_bytes()
    ram = available // MIB
    cpu = cpu_limit()
    if memory_mb is not None:
        ram = min(ram, memory_mb)
    if threads is not None:
        cpu = min(cpu, threads)
    return java_memory(tool, ram, source=source, memory_limit_mb=memory_mb,
                       cpu=cpu, threads=min(cpu, 4) if tool == 'qualimap' else cpu)


def _peaks(tool, ref_bytes, index_bytes, threads, sort_mb, tuning, batch):
    """Return index stage peak, job peak and concurrent CPU helper count."""
    _, factor, fixed = PROFILES[tool]
    base = fixed + math.ceil(ref_bytes * factor / MIB)
    sort = sort_mb * (threads if batch else 1) + 128
    if tool == 'gem3-mapper':
        # Provisional factors rounded up from the observed index/FASTA (4.30)
        # and indexer RSS/FASTA (5.94) on a large reference. Keep per-process
        # and thread buffers independent. A common file is not shared RSS.
        build = (6 * ref_bytes + MIB - 1) // MIB + 384 + threads * 64
        if index_bytes is not None:
            build = 0
            base = (index_bytes + MIB - 1) // MIB + fixed
        return build, max(base + threads * 64, sort), 0
    if tool == 'seqmap':
        base = max(base, 1025 - 128)
        return 0, base + sort + threads * tuning, 0
    working = base + threads * 32
    # Batch tools write to files. In the full cycle some pipelines overlap
    # mapper, annotation and sort. Keep the old allowance where uncalibrated.
    if batch:
        return 0, max(working, sort), 0
    helpers = 0 if tool in ('graphmap', 'nextgenmap') else 2
    return 0, working + sort, helpers


def _plan(tool, count, ref_bytes, limits, cpu, ram, index_bytes, *, batch=False, source=None, observed=None):
    require(tool in PROFILES, 'Нет профиля ресурсов для ' + str(tool))
    require(isinstance(limits, dict) and limits.keys() <= _LIMITS, 'Неизвестная настройка ресурсов')
    for key, value in limits.items():
        _positive(value, key)
    _positive(count, 'jobs')
    _positive(cpu, 'cpu')
    require(type(ram) is int and ram >= 0, 'Недопустимый объём RAM')
    require(type(ref_bytes) is int and ref_bytes > 0, 'Нужен непустой референс')
    if index_bytes is not None:
        require(tool == 'gem3-mapper' and type(index_bytes) is int and index_bytes > 0,
                'Нужен непустой индекс GEM3')
    cpu = min(cpu, limits.get('cpu', cpu))
    ram = min(ram, limits.get('memory_mb', ram))
    merge = 0 if batch else 128
    map_cpu = max(1, cpu - int(not batch))
    tuning = limits.get('seqmap_memory_mb', 512)
    sort_mb = _positive(limits.get('sort_memory_mb', 128), 'sort_memory_mb', 64, 65536)
    preferred = PROFILES[tool][0]
    threads = limits['max_threads'] if batch else min(preferred, map_cpu, limits.get('max_threads', preferred))
    maximum = min(count, limits.get('max_jobs', count))
    result = dict(resource_model=MODEL, mapper=tool, ref_bytes=ref_bytes, batch=batch,
                  cpu=cpu, source=source,
                  merge_reserve_mb=merge, merge_threads=int(not batch), sort_memory_mb=sort_mb,
                  minimum_free_mb=limits.get('minimum_free_mb', 256))
    if index_bytes is not None:
        result['index_bytes'] = index_bytes
    if tool == 'mapme':
        # MapMe adapts to the assigned cap. Choose a reserve before allocating
        # the remainder, otherwise an expandable cap always appears to need yellow.
        required = max(273, sort_mb + 128) + merge
        decision = memory_decision(ram, required)
        if decision['memory_level'] == 'blocked':
            raise _shortfall('MapMe и SAMtools', ram, required, **result, phase='mapping')
        usable = ram - decision['system_reserve_mb'] - merge
        result.update(decision, required_mb=usable + merge)
        return dict(result, parallel_jobs=1, mapper_threads=threads, mapme_memory_mb=usable,
                    estimated_job_mb=usable, estimated_index_mb=usable)

    if observed is not None:
        require(tool == 'gem3-mapper' and isinstance(observed, dict), 'Неизвестный профиль измерений')
        result['observed'] = observed

    def peaks(n):
        build, job, helpers = _peaks(tool, ref_bytes, index_bytes, n, sort_mb, tuning, batch)
        if observed:
            if build:
                build = max(build, observed['index_mb'])
            job = max(job, observed['job_mb'])
        return build, job, helpers

    # Indexing and mapping do not overlap. Prefer a green plan even if it
    # means fewer workers or threads. Batch commands already fix their threads.
    build, job, _ = peaks(threads if batch else 1)
    decision = memory_decision(ram, max(build, job + merge))
    reserve = decision['system_reserve_mb']
    usable = ram - reserve - merge

    def candidate(n):
        build, job, helpers = peaks(n)
        # A frozen batch command or the minimal one-thread pipeline may
        # time-share a single CPU. Never add another process in that case.
        by_cpu = max(1, map_cpu // (n + helpers))
        slots = min(maximum, by_cpu, max(0, usable // job))
        return dict(estimated_index_mb=build, estimated_job_mb=job, mapper_threads=n,
                    parallel_jobs=slots, cpu_oversubscribed=n + helpers > map_cpu)

    while True:
        choice = candidate(threads)
        build = choice['estimated_index_mb']
        if build <= ram - reserve and choice['parallel_jobs']:
            if batch or threads == 1 or not choice['cpu_oversubscribed']:
                break
        if batch or threads == 1:
            indexing = build > 0 and build > ram - reserve
            label = 'построения индекса GEM3' if indexing else tool
            needed = max(build, choice['estimated_job_mb'] + merge)
            raise _shortfall(label, ram, needed, **result, **choice,
                             phase='index' if indexing else 'mapping')
        threads -= 1
    # Batch command lines already contain a frozen worker count.
    if not batch and threads > 1 and maximum > choice['parallel_jobs']:
        extra = candidate(threads // 2)
        if (extra['parallel_jobs'] > choice['parallel_jobs'] and
                extra['parallel_jobs'] * extra['mapper_threads'] >= choice['parallel_jobs'] * threads):
            choice = extra
    peak = max(choice['estimated_index_mb'], choice['parallel_jobs'] * choice['estimated_job_mb'] + merge)
    result.update(decision, required_mb=peak)
    return dict(result, **choice, seqmap_memory_mb=tuning)


def schedule(tool, count, ref_bytes, limits, cpu, ram, *, index_bytes=None, observed=None):
    """Full-cycle policy for the supplied snapshot (also usable for offline planning)."""
    return _plan(tool, count, ref_bytes, limits, cpu, ram, index_bytes, observed=observed)


def batch_policy(tool, count, ref_bytes, threads, sort_memory_mb, parallel_jobs, *, index_bytes=None):
    require(tool not in ('mapme', 'seqmap'), 'Для этой программы нужен нативный бюджет')
    available, source = memory_available_bytes()
    limits = dict(max_threads=threads, sort_memory_mb=sort_memory_mb, max_jobs=parallel_jobs)
    return _plan(tool, count, ref_bytes, limits, cpu_limit(), available // MIB,
                 index_bytes, batch=True, source=source)


def refresh(policy, *, index_bytes=None):
    """After indexing, the approved concurrency, memory and CPU can only decrease."""
    if policy['mapper'] == 'gem3-mapper':
        require(type(index_bytes) is int and index_bytes > 0, 'Нужен непустой индекс GEM3')
    available, source = memory_available_bytes()
    limits = dict(max_threads=policy['mapper_threads'], sort_memory_mb=policy['sort_memory_mb'],
                  minimum_free_mb=policy['minimum_free_mb'])
    if 'seqmap_memory_mb' in policy:
        limits['seqmap_memory_mb'] = policy['seqmap_memory_mb']
    updated = _plan(policy['mapper'], policy['parallel_jobs'], policy['ref_bytes'], limits,
                    min(policy['cpu'], cpu_limit()), min(policy['memory_mb'], available // MIB),
                    index_bytes, batch=policy['batch'], source=source, observed=policy.get('observed'))
    if policy['mapper'] == 'mapme':
        # Its adaptive cap otherwise fills the entire remaining budget.
        # Leave room for sampling jitter without eating into the OS reserve.
        margin = min(64, max(0, updated['estimated_job_mb'] - max(273, updated['sort_memory_mb'] + 128)))
        updated['mapme_memory_mb'] -= margin
        updated['estimated_job_mb'] -= margin
        updated['required_mb'] -= margin
        updated['admission_margin_mb'] = margin
    return dict(policy, **updated)


class Admission:
    """Serialize check + reservation. A worker can wait only for existing owners.

    No RSS credit is taken for partly loaded processes. This intentionally
    favors waiting over spending the same live headroom twice. A release or
    cancellation wakes waiters even if mapping never produced an output.
    """
    def __init__(self, policy, *, check, on_change=None):
        self.policy = policy
        self.check = check
        self._notice = (policy.get('memory_level'), policy.get('memory_warning'))
        self._on_change = on_change
        self._condition = threading.Condition()
        self._active = {}
        self._owners = set()

    def _try_admit(self, identifier, amount, outstanding):
        p = self.policy
        available, source = memory_available_bytes()
        measured = min(p['memory_mb'], available // MIB)
        merge = 0 if identifier == 'index' else p['merge_reserve_mb']
        required = amount + merge + outstanding
        decision = memory_decision(measured, required)
        # Let other jobs finish before spending the green reserve. If a
        # single job still needs yellow, warn just before granting its slot.
        if outstanding and decision['memory_level'] != 'green':
            return False
        if decision['memory_level'] == 'blocked':
            free = max(0, measured - decision['yellow_reserve_mb'] - merge)
            label = 'построения индекса GEM3' if identifier == 'index' and p['mapper'] == 'gem3-mapper' else p['mapper']
            raise _shortfall(label, measured, required, source=source, requested_mb=amount,
                             available_mb=free, reserved_jobs_mb=outstanding, phase='admission')
        # The threshold amounts can change while a job stays in yellow.
        notice = (decision['memory_level'], decision['memory_warning'])
        if notice != self._notice:
            if self._on_change is not None:
                self._on_change(dict(decision, identifier=identifier))
            self._notice = notice
        return True

    def _acquire(self, identifier, amount):
        while True:
            self.check()
            if (len(self._active) < self.policy['parallel_jobs']
                    and self._try_admit(identifier, amount, sum(self._active.values()))):
                self._active[identifier] = amount
                return
            self._condition.wait(.2)

    @contextmanager
    def reserve(self, identifier, *, amount_mb=None):
        amount = self.policy['estimated_job_mb'] if amount_mb is None else amount_mb
        _positive(amount, 'reservation')
        with self._condition:
            require(identifier not in self._owners, 'Повторная заявка на ресурсы')
            self._owners.add(identifier)
        try:
            with self._condition:
                self._acquire(identifier, amount)
            self.check()
            yield
        finally:
            with self._condition:
                self._active.pop(identifier, None)
                self._owners.remove(identifier)
                self._condition.notify_all()

    def recheck(self, identifier):
        """Reacquire before a delayed launch, e.g. after staging input files.

        Drop the old charge first so two staged workers can never wait on
        each other indefinitely if unrelated processes have taken memory.
        """
        with self._condition:
            require(identifier in self._active, 'Нет резерва для задания')
            amount = self._active.pop(identifier)
            self._condition.notify_all()
            self._acquire(identifier, amount)


def mapme_batch_budget(workers, available, evidence):
    _positive(workers, 'workers')
    # The auto-sized index cap must already leave the system reserve intact.
    # Otherwise a small machine would be refused solely because of our own cap.
    reserve = max(_green_reserve(available // MIB) * MIB, available // 4)
    usable = (available - reserve) // MIB
    if usable < 128:
        raise _shortfall('MapMe', available // MIB, 128, source=evidence, phase='mapping')
    workers = min(workers, usable // 128)
    return dict(workers=workers, source=evidence, reserved_bytes=reserve, memory_mb=available // MIB,
                index_mib=usable, per_process_mib=usable // workers)


def seqmap_batch_budget(workers, requested, available, evidence):
    _positive(workers, 'workers')
    reserve = max(1024 * MIB, available // 4)
    share = max(0, available - reserve) // workers // MIB
    require(share >= 64, 'Недостаточно доступной RAM для SeqMap с резервом; уменьшите число процессов')
    require(requested is None or (type(requested) is int and 64 <= requested <= share),
            f'Бюджет SeqMap превышает доступную долю RAM: максимум {share} МиБ на процесс')
    return {'policy':'Linux available RAM minus max(1 GiB,25%), divided among workers',
            'source':evidence, 'workers':workers, 'reserved_bytes':reserve, 'memory_mb':available // MIB,
            'requested_per_process_mib':requested, 'per_process_mib':share if requested is None else requested,
            'hard_limit':False,
            'meaning':'SeqMap /available_memory estimate; disables allocation-based detection, not an OS memory limit'}


def native_policy(tool, budget, threads, sort_memory_mb, *, grouped=False):
    """Add pool admission to the native SeqMap/MapMe allocation contract.

    Native caps retain the older 25% reserve. The live system reserve is
    independent and does not raise those per-process caps.
    """
    require(tool in ('seqmap', 'mapme'), 'Неизвестный нативный бюджет')
    _positive(threads, 'threads', high=64)
    _positive(sort_memory_mb, 'sort_memory_mb', 64, 65536)
    cpu = cpu_limit()
    ram = budget['memory_mb']
    amount = budget['per_process_mib']
    if tool == 'mapme':
        if grouped:
            # The group command is generated at execution time. Both the mapper
            # and its concurrent SAMtools pipeline must fit the live CPU quota.
            threads = min(threads, cpu)
            minimum = max(273, sort_memory_mb + 128)
            if amount < minimum:
                raise ResourceError(f'Группа MapMe с сортировкой требует не менее {minimum} МиБ, '
                                    f'после резерва доступно {amount} МиБ.',
                                    **budget, phase='mapping', required_mb=minimum, memory_level='blocked')
        amount = max(amount, 128 + sort_memory_mb * (1 if grouped else threads))
    elif tool == 'seqmap':
        threads = 1
    index = budget.get('index_mib', 0)
    decision = memory_decision(ram, max(amount, index))
    if decision['memory_level'] == 'blocked':
        raise _shortfall(f'{tool} с учётом сортировки', ram, max(amount, index), **budget, phase='mapping')
    usable = ram - decision['system_reserve_mb']
    workers = min(budget['workers'], max(1, cpu // threads), usable // amount)
    decision['required_mb'] = max(amount * workers, index)
    return dict(budget, resource_model=MODEL, mapper=tool, cpu=cpu, batch=True,
                parallel_jobs=workers, workers=workers, mapper_threads=threads,
                estimated_index_mb=index, estimated_job_mb=amount,
                sort_memory_mb=sort_memory_mb, merge_reserve_mb=0, **decision)


def history_floor(project, identity):
    """Use only matching local observations. An incomplete or unrelated run
    must never weaken the built-in profile or make the planner unusable.
    """
    from .io import read_json
    root = Path(project).resolve()/'runs'
    floors = dict(identity=identity, index_mb=0, job_mb=0, runs=0)
    if root.is_symlink():
        return floors
    for path in root.glob('*/monitoring/resource-observation.json'):
        try:
            if (not path.is_file() or path.stat().st_size > 8192 or
                    path.resolve() != path or path.parent.parent.name.startswith('.')):
                continue
            item = read_json(path)
            if (not isinstance(item, dict) or item.get('resource_model') != MODEL
                    or item.get('identity') != identity or item.get('run_id') != path.parent.parent.name):
                continue
            for key in ('index_mb', 'job_mb'):
                value = item.get(key)
                if type(value) is int and 0 < value <= 2**30:
                    floors[key] = max(floors[key], value)
            floors['runs'] += 1
        except (OSError, ValueError, RuntimeError):
            continue
    return floors


def observation(mapping_dir, summary):
    """Summarize completed stages without ever charging a pool peak per worker."""
    from .io import read_json
    try:
        before = read_json(mapping_dir/'resource-plan.pre-index.json')
        after = read_json(mapping_dir/'resource-plan.json')
        identity = before['observed']['identity']
    except (OSError, ValueError, TypeError, KeyError):
        return None
    if (summary.get('owner_lost') or not isinstance(after, dict) or
            before.get('resource_model') != MODEL or before.get('mapper') != 'gem3-mapper'):
        return None
    result = {}
    for stage, key in [('mapping.index', 'index_mb'), ('mapping.align', 'job_mb')]:
        if key == 'index_mb' and not before.get('estimated_index_mb'):
            continue  # Checking an existing index cannot calibrate a new build.
        if key == 'job_mb' and after.get('status') != 'ready':
            continue  # Some launches can be refused before a task event exists.
        tasks = [task for task in summary['tasks'] if task['stage'] == stage]
        if not tasks or any(task['status'] != 'succeeded' for task in tasks):
            continue
        stats = summary['stages'].get(stage, {})
        peak = stats.get('max_command_wait4_bytes') or 0
        if key == 'index_mb' or after.get('parallel_jobs') == 1:
            peak = max(peak, stats.get('peak_rss_bytes') or 0)
        if peak > 0:
            result[key] = (peak + MIB - 1) // MIB
    if result:
        return dict(resource_model=MODEL, identity=identity, run_id=summary['run_id'], **result)
