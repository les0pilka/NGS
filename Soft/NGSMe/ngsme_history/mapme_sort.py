"""A private, single-client CPU reservation for a grouped MapMe process.

The mapper connects once after loading the index. S is acknowledged only after
outstanding compute permits fit the reduced ceiling. M releases that ceiling.
The producer does not wait for the consumer between checkpoints, so an
unacknowledged request may safely fall back to a serial sort after its exit.
"""
from concurrent.futures import wait
from contextlib import contextmanager, ExitStack
from pathlib import Path
import socket
from tempfile import TemporaryDirectory
from time import monotonic


class SortControl:
    def __init__(self, entry, check):
        self.entry = entry
        self.check = check
        self.listener = self.channel = None
        self.path = None
        self.stack = ExitStack()

    def __enter__(self):
        if self.entry.get('dynamic_threads'):
            try:
                # Private 0700 directory and short name independent of the length
                # of the project path or a Conda prefix. No TCP or network port.
                root = self.stack.enter_context(TemporaryDirectory(prefix='mapme-', dir='/tmp'))
                self.path = str(Path(root) / 'sort')
                self.listener = self.stack.enter_context(socket.socket(socket.AF_UNIX))
                self.listener.bind(self.path)
                self.listener.listen(1)
                self.listener.settimeout(0.2)
            except OSError:
                self.stack.close()
                self.listener = self.path = None
                self.entry.update(dynamic_threads=False, sort_control='static_fallback')
                self.entry['mapper_threads'] -= self.entry['pipeline_threads']
            else:
                self.entry.update(sort_control='active', sort_acknowledged=0, sort_released=0)
        return self

    def __exit__(self, *exc):
        self.stack.close()

    def _exchange(self, token):
        if self.channel is None:
            connection, _ = self.listener.accept()
            self.channel = self.stack.enter_context(connection)
            self.channel.settimeout(0.1)
        self.channel.sendall(token)
        deadline = monotonic() + 3
        while True:
            self.check()
            try:
                if self.channel.recv(1) != token:
                    raise ConnectionError('MapMe sort coordination ended')
                return
            except socket.timeout:
                if monotonic() >= deadline:
                    raise

    def _disconnect(self):
        self.entry['sort_control'] = 'serial_fallback'
        self.stack.close()
        self.listener = None

    @contextmanager
    def permit(self, future, timing):
        if future.done():
            future.result()
            yield
            return
        started = monotonic()
        acknowledged = False
        if self.listener is not None:
            try:
                self._exchange(b'S')
            except OSError:
                self._disconnect()
            else:
                self.entry['sort_acknowledged'] += 1
                acknowledged = True
        if not acknowledged:
            # Never launch SAMtools on an assumed reduction. A closed socket
            # can also mean the mapper has already published its last BAM.
            while not future.done():
                self.check()
                wait([future], timeout=0.1)
        # The producer can finish while the peer is sending its acknowledgement.
        if future.done():
            future.result()
        timing.update(sort_acknowledged=acknowledged, sort_barrier_s=round(monotonic() - started, 6))
        try:
            yield
        except BaseException:
            self._disconnect()
            raise
        else:
            if acknowledged and not future.done():
                try:
                    self._exchange(b'M')
                except OSError:
                    self._disconnect()
                else:
                    self.entry['sort_released'] += 1
            # In particular, never enqueue a provisional result after learning
            # that the native process failed during the sort or release.
            if future.done():
                future.result()
