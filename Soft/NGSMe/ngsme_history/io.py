"""Bounded JSON, durable atomic files, safe project paths and local locking."""
import hashlib
import json
import os
import tempfile
import time
from contextlib import contextmanager
from pathlib import Path, PurePosixPath

from .validation import HistoryError, loads, require


def encoded(value, pretty=False):
    return (json.dumps(value, ensure_ascii=False, sort_keys=True, allow_nan=False,
                       indent=2 if pretty else None, separators=None if pretty else (',', ':')) + '\n').encode('utf-8')


def read_json(path):
    with Path(path).open('rb') as stream:
        data = stream.read(64 * 1024 * 1024 + 1)
    require(len(data) <= 64 * 1024 * 1024, 'JSON exceeds limit')
    return loads(data)


def atomic(path, data):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = None
    try:
        with tempfile.NamedTemporaryFile(dir=path.parent, prefix='.' + path.name, delete=False) as f:
            tmp = Path(f.name)
            f.write(data)
            f.flush()
            os.fsync(f.fileno())
        os.replace(tmp, path)
    finally:
        if tmp:
            tmp.unlink(missing_ok=True)


def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def local_path(root, relative):
    p = PurePosixPath(relative)
    require(relative and not p.is_absolute() and '..' not in p.parts and '\\' not in relative
            and ':' not in relative and '\x00' not in relative, 'Unsafe project_relative path')
    root = Path(root).resolve()
    resolved = (root / relative).resolve()
    require(resolved == root or root in resolved.parents, 'Path/symlink escapes project')
    return resolved


@contextmanager
def locked(path, timeout=15):
    """OS advisory lock, tested on local filesystems only; crash releases ownership."""
    path = Path(path)
    require(not path.is_symlink(), 'Lock must not be a symlink')
    with path.open('a+b') as f:
        if f.tell() == 0:
            f.write(b'\0')
            f.flush()
        deadline = time.monotonic() + timeout
        while True:
            try:
                if os.name == 'nt':
                    import msvcrt
                    f.seek(0)
                    msvcrt.locking(f.fileno(), msvcrt.LK_NBLCK, 1)
                else:
                    import fcntl
                    fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
                break
            except OSError as e:
                if time.monotonic() >= deadline:
                    raise HistoryError('History lock timeout') from e
                time.sleep(0.05)
        try:
            yield
        finally:
            if os.name == 'nt':
                f.seek(0)
                msvcrt.locking(f.fileno(), msvcrt.LK_UNLCK, 1)
            else:
                fcntl.flock(f, fcntl.LOCK_UN)
