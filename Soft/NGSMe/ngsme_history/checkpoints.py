"""Durable, run-local checkpoints for completed steps of the full cycle."""
import errno
from functools import lru_cache
import hashlib
import os
from pathlib import Path
import re
import shutil

from .io import atomic, digest, encoded, local_path, read_json
from .validation import require

SCHEMA = 1
_NAME = re.compile(r'[A-Za-z0-9][A-Za-z0-9._-]{0,159}')


def enabled(plan):
    return plan.get('resume_schema') == SCHEMA


def _name(key):
    require(isinstance(key, str) and _NAME.fullmatch(key), 'Недопустимое имя контрольной точки или запуска')
    return key


def source_for(root, plan):
    if not enabled(plan) or not plan.get('resume_from'):
        return None
    root = Path(root)
    source = root.parent / _name(plan.get('resume_checkpoint_run', plan['resume_from']))
    require(source != root and source.resolve() == source and source.is_dir(),
            'Исходный каталог запуска недоступен или подменён')
    if plan.get('resume_source_sha256'):
        require(_plan(source) == plan['resume_source_sha256'], 'Сохранённый план продолжения изменён')
    return source


def _path(root, relative):
    require(isinstance(relative, str) and relative and Path(relative).as_posix() == relative
            and local_path(root, relative) == root / relative and root.resolve() == root
            and not (root / relative).is_symlink(), f'Небезопасный путь контрольной точки: {relative}')
    return root / relative


def _file(root, relative):
    path = _path(root, relative)
    require(path != root and path.parts[len(root.parts)] not in ('checkpoints', 'genome-plan.json'),
            'Недопустимый файл контрольной точки')
    return path


def _stamp(path):
    st = path.stat()
    return st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns, st.st_ctime_ns


@lru_cache(maxsize=1024)
def _digest(path, stamp):
    # Each CLI operation starts with an empty cache. The ctime also changes
    # when a hard link is added, or content is edited and the mtime reset.
    return digest(path)


def fingerprint(path):
    path = Path(path)
    require(path.is_file(), f'Файл недоступен: {path}')
    before = _stamp(path)
    sha = _digest(path, before)
    require(before == _stamp(path), f'Файл менялся во время проверки: {path}')
    return {'bytes': before[2], 'sha256': sha}


def _plan(root):
    path = _path(root, 'genome-plan.json')
    return fingerprint(path)['sha256'] if path.exists() else None


def _checksum(marker):
    return hashlib.sha256(encoded({k: v for k, v in marker.items() if k != 'checksum'})).hexdigest()


def _sync_directory(directory):
    fd = os.open(directory, os.O_RDONLY | os.O_DIRECTORY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


def sync_run(root):
    """Persist the plan and its newly created runs/<ID> directory before any work."""
    for directory in (root, root.parent, root.parent.parent):
        _sync_directory(directory)


def save(root, key, files, data=None):
    root = Path(root)
    target = _path(root, 'checkpoints/' + _name(key) + '.json')
    require(not target.exists(), f'Повторная запись контрольной точки: {key}')
    records, directories = {}, set()
    for path in files:
        path = Path(path)
        require(root in path.parents, f'Файл вне каталога запуска: {path}')
        relative = path.relative_to(root).as_posix()
        if relative not in records:
            path = _file(root, relative)
            records[relative] = fingerprint(path)
            with path.open('rb') as handle:
                os.fsync(handle.fileno())
            for directory in path.parents:
                if directory == root:
                    break
                directories.add(directory)
    require(records and (data is None or isinstance(data, dict)), 'Пустая или неверная контрольная точка')
    marker = dict(schema=SCHEMA, run_id=root.name, plan_sha256=_plan(root), key=key, files=records, data=data or {})
    for directory in sorted(directories, key=lambda p: len(p.parts), reverse=True):
        _sync_directory(directory)
    marker['checksum'] = _checksum(marker)
    atomic(target, encoded(marker, True))
    _sync_directory(target.parent)
    _sync_directory(root)
    return marker


def keys(source, prefix):
    if source is None:
        return []
    directory = _path(Path(source), 'checkpoints')
    return sorted(_name(p.stem) for p in directory.glob('*.json') if p.stem.startswith(prefix))


def describe(source, key):
    target = _path(source, 'checkpoints/' + _name(key) + '.json')
    if not target.exists():
        return None
    require(target.is_file(), f'Некорректная контрольная точка: {key}')
    marker = read_json(target)
    require(isinstance(marker, dict) and marker.get('checksum') == _checksum(marker)
            and marker.get('schema') == SCHEMA and marker.get('key') == key
            and marker.get('run_id') == source.name and marker.get('plan_sha256') == _plan(source)
            and isinstance(marker.get('data'), dict) and isinstance(marker.get('files'), dict)
            and marker['files'], f'Контрольная точка повреждена или относится к другому плану: {key}')
    return marker


def load(source, key, missing_ok=False):
    """missing_ok is only for parts intentionally retired after a verified merge."""
    if source is None:
        return None
    source = Path(source)
    marker = describe(source, key)
    if marker is None:
        return None
    missing = False
    for relative, record in marker['files'].items():
        path = _file(source, relative)
        if missing_ok and not path.exists():
            missing = True
            continue
        require(fingerprint(path) == record, f'Файл контрольной точки изменён: {path}')
    return None if missing else marker


def restore(source, root, marker):
    """Share immutable outputs. Callers rewrite run-specific metadata by atomic replacement."""
    source, root = Path(source), Path(root)
    require(source != root and marker == describe(source, marker['key']), 'Контрольная точка изменилась')
    for relative, record in marker['files'].items():
        src, dest = _file(source, relative), _file(root, relative)
        dest.parent.mkdir(parents=True, exist_ok=True)
        require(not dest.exists(), f'Файл назначения уже существует: {dest}')
        try:
            os.link(src, dest, follow_symlinks=False)
        except OSError as exc:
            if exc.errno not in (errno.EXDEV, errno.EPERM, errno.EOPNOTSUPP, errno.EMLINK):
                raise
            with src.open('rb') as inp, dest.open('xb') as out:
                shutil.copyfileobj(inp, out, 1024 * 1024)
        require(not dest.is_symlink() and fingerprint(dest) == record, f'Ошибка восстановления: {dest}')
