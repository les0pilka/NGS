"""Disk-backed FIFO between one grouped MapMe sorter and the binary BAM merger."""
from collections import deque
from pathlib import Path
import shutil
from threading import Condition
from time import monotonic

from .validation import require

MIB = 1024 ** 2


def options(cfg, mapper, grouped):
    """Only newly opted-in, grouped full-cycle plans use the byte budget."""
    if 'mapme_merge_queue_mb' not in cfg:
        return {}
    limit = cfg['mapme_merge_queue_mb']
    require(mapper == 'mapme' and grouped, 'mapme_merge_queue_mb требует группировки MapMe')
    require(type(limit) is int and limit > 0, 'mapme_merge_queue_mb должен быть целым числом МиБ больше нуля')
    return dict(mapme_merge_queue_mb=limit)


def part_bytes(part):
    return part.bam.stat().st_size + Path(str(part.bam) + '.bai').stat().st_size


def merge_depth(index, count):
    """Rewrites of a zero-based leaf in MappingRun's binary carry and final fold."""
    depth = 0
    while count > 1:
        # Left subtree is the largest complete power-of-two prefix shorter than count.
        split = 1 << ((count - 1).bit_length() - 1)
        if index < split:
            return depth + split.bit_length()
        depth += 1
        index -= split
        count -= split
    return depth


class ReadyBams:
    """A single grouped sorter hands verified files to one serial merger.

    The sorter estimates a lane before starting and charges its actual size
    afterwards. The consumer takes ownership before any cascaded merges.
    Neither subprocesses nor joins run under the condition.
    """

    def __init__(self, root, limit_mb, minimum_free_mb, check, *, lanes, save_space):
        self.root = root
        self.limit = limit_mb * MIB
        self.reserve = minimum_free_mb * MIB
        self.check = check
        self.lanes = lanes
        self.save_space = save_space
        self.changed = Condition()
        self.pending = deque()
        self.direct = None
        self.closed = False
        self.busy = False
        self.queued = self.peak_bytes = self.peak_parts = 0
        self.submitted = self.handoffs = self.peak_handoff = self.peak_with_waiting = 0
        self.waits = dict(disk=0., queue=0.)
        self.merge_count = self.rewritten_bytes = self.rewritten_records = 0
        self.next_lane = self.output = self.sort_work = 0
        self.live = {}
        self.native = deque()

    def _cost(self, size, depth):
        # With immediate retirement only one additional output is live at
        # once. Otherwise every remaining ancestor will occupy space.
        return size * (int(depth > 0) if self.save_space else depth)

    def _pause(self, reason):
        start = monotonic()
        self.changed.wait(.1)
        self.waits[reason] += monotonic() - start

    def _wait(self, size, work):
        while True:
            self.check()
            needed = self.reserve + self.output + sum(self.native) + work
            if shutil.disk_usage(self.root).free < needed:
                # No new lane can arrive until this producer is admitted.
                require(self.busy or self.pending or self.native,
                        f'Мало места для очереди MapMe и слияния BAM: нужно {(needed + MIB - 1) // MIB} МиБ')
                self._pause('disk')
            elif self.queued + size <= self.limit or (not self.pending and not self.busy):
                return
            else:
                self._pause('queue')

    def before_group(self, estimated_bytes, native=()):
        # The scheduler already allows one merge copy for each lane.
        with self.changed:
            if not self.save_space:
                estimated_bytes += sum(size * max(0, merge_depth(i, self.lanes)-1)
                                       for i, size in enumerate(native, self.next_lane))
            self._wait(0, estimated_bytes)
            self.native.extend(native)

    def group_done(self):
        with self.changed:
            self.native.clear()
            self.changed.notify_all()

    def before_sort(self, source):
        size = source.stat().st_size
        with self.changed:
            if self.native:
                self.native.popleft()  # Already on disk, even if the mapper is still running.
                self.changed.notify_all()
            work = 2 * size + self._cost(size, merge_depth(self.next_lane, self.lanes))
            self._wait(size, work)
            self.sort_work = work

    def put(self, part):
        if part is None:
            # Always signal end of input, even if the merge cancelled us.
            with self.changed:
                self.closed = True
                self.changed.notify_all()
            return
        size = part_bytes(part)
        with self.changed:
            # Drop the sort reservation before any admission wait. A merge
            # must never wait for the producer to enqueue its finished file.
            self.sort_work = 0
            self.changed.notify_all()
            self.peak_with_waiting = max(self.peak_with_waiting, self.queued + size)
            depth = merge_depth(self.next_lane, self.lanes)
            cost = self._cost(size, depth)
            self._wait(size, cost)
            self.live[part.bam] = (size, depth)
            self.next_lane += 1
            self.output += cost
            self.submitted += size
            if size > self.limit:
                # An oversized file is passed synchronously to the idle merger.
                self.handoffs += 1
                self.peak_handoff = max(self.peak_handoff, size)
                self.direct = part
                self.changed.notify_all()
                while self.direct is not None:
                    self.check()
                    self._pause('queue')
            else:
                self.pending.append((part, size))
                self.queued += size
                self.peak_bytes = max(self.peak_bytes, self.queued)
                self.peak_parts = max(self.peak_parts, len(self.pending))
                self.changed.notify_all()

    def get(self):
        with self.changed:
            while not self.pending and self.direct is None:
                if self.closed:
                    return None
                self.check()
                self.changed.wait(.1)
            if self.direct is not None:
                part, self.direct = self.direct, None
            else:
                part, size = self.pending.popleft()
                self.queued -= size
            self.busy = True
            self.changed.notify_all()
            return part

    def accepted(self):
        with self.changed:
            self.busy = False
            self.changed.notify_all()

    def before_merge(self, left, right):
        inputs = part_bytes(left) + part_bytes(right)
        with self.changed:
            while True:
                self.check()
                needed = self.reserve + max(inputs, self.output) + self.sort_work + sum(self.native)
                if shutil.disk_usage(self.root).free >= needed:
                    return
                # Only independently running writers may be awaited. They
                # release these estimates before waiting for any queue credit.
                require(self.sort_work or self.native,
                        f'Мало места для слияния BAM: нужно {(needed + MIB - 1) // MIB} МиБ')
                self._pause('disk')

    def merged(self, left, right, part):
        size = part_bytes(part)
        with self.changed:
            # Reconcile actual compressed sizes after each verified merge.
            a, depth = self.live.pop(left.bam)
            b, other_depth = self.live.pop(right.bam)
            require(depth == other_depth and depth > 0, 'Изменился порядок слияния BAM MapMe')
            self.output -= self._cost(a + b, depth)
            self.live[part.bam] = (size, depth - 1)
            self.output += self._cost(size, depth - 1)
            self.changed.notify_all()
        self.merge_count += 1
        self.rewritten_bytes += part.bam.stat().st_size
        self.rewritten_records += part.records

    def summary(self):
        return dict(limit_bytes=self.limit, reserve_bytes=self.reserve, peak_bytes=self.peak_bytes,
                    peak_parts=self.peak_parts, peak_with_waiting_bytes=self.peak_with_waiting,
                    direct_handoffs=self.handoffs, largest_direct_bytes=self.peak_handoff,
                    submitted_bytes=self.submitted, disk_wait_s=round(self.waits['disk'], 6),
                    queue_wait_s=round(self.waits['queue'], 6), merge_count=self.merge_count,
                    rewritten_bam_bytes=self.rewritten_bytes, rewritten_records=self.rewritten_records)
