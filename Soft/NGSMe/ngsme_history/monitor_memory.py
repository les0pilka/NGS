"""Best-effort RAM and swap measurements and cgroup-wide OOM evidence."""
from collections import defaultdict

from . import resource_manager


BYTE_FIELDS = ('mem_available_bytes', 'effective_available_bytes', 'swap_free_bytes', 'swap_total_bytes')


def _reading(row, name):
    value = row.get(name) if isinstance(row, dict) else None
    return value if type(value) is int and value >= 0 else None


def memory_sample():
    """Keep the optional probe independent of the resource checks that gate a launch."""
    try:
        row = resource_manager.snapshot()
    except Exception:
        # A failed probe must never replace a child status. Interrupts still propagate.
        row = {}
    return {name: _reading(row, name) for name in (*BYTE_FIELDS, 'oom_kill')}


def _delta(start, end):
    # A counter reset or a missing endpoint makes the difference unknown.
    return end - start if start is not None and end is not None and end >= start else None


def kill_diagnosis(exit_code, before, *, cancelled=False):
    """Describe evidence for a failed process without attributing a group event to its PID."""
    if cancelled or exit_code not in (-9, 137):
        return None
    start = _reading(before, 'oom_kill')
    end = _reading(memory_sample(), 'oom_kill')
    delta = _delta(start, end)
    cause = 'Процесс завершён сигналом SIGKILL.' if exit_code == -9 else 'Код 137 может означать SIGKILL.'
    if delta:
        detail = (f'В cgroup зафиксирована нехватка памяти (OOM, oom_kill +{delta}). '
                  'По этому счётчику нельзя определить, какой процесс остановило ядро.')
    else:
        counter = 'Счётчик oom_kill в cgroup не изменился.' if delta == 0 else 'Нет сопоставимых показаний oom_kill.'
        detail = counter + ' Причина неизвестна. Нехватка памяти (OOM) не подтверждена.'
    return dict(exit_code=exit_code, oom_kill_before=start, oom_kill_after=end, oom_kill_delta=delta,
                message=cause + ' ' + detail)


def _empty():
    return dict.fromkeys(['min_' + name for name in BYTE_FIELDS] + ['oom_kill_delta'])


class MemoryWindows:
    """Stream system measurements over the union of each stage's active intervals."""
    def __init__(self, windows):
        self.pending = sorted(windows, reverse=True)
        self.active_until = {}
        self.last_counter = {}
        self.totals = defaultdict(_empty)

    def observe(self, row):
        t = row['t']
        while self.pending and self.pending[-1][0] <= t:
            start, end, key = self.pending.pop()
            previous_end = self.active_until.get(key)
            if previous_end is None or previous_end < start:
                # A gap between two jobs can contain unrelated OOM events.
                self.last_counter.pop(key, None)
                self.active_until[key] = end
            else:
                self.active_until[key] = max(previous_end, end)
        readings = {'min_' + name: _reading(row, name) for name in BYTE_FIELDS}
        current = _reading(row, 'oom_kill')
        for key, end in list(self.active_until.items()):
            if end < t:
                del self.active_until[key]
                continue
            result = self.totals[key]
            for name, value in readings.items():
                if value is not None and (result[name] is None or value < result[name]):
                    result[name] = value
            if current is not None:
                delta = _delta(self.last_counter.get(key), current)
                if delta is not None:
                    result['oom_kill_delta'] = (result['oom_kill_delta'] or 0) + delta
                self.last_counter[key] = current
