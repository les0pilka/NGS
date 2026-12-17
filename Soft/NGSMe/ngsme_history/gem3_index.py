"""Provenance for optional reuse of a completed full-cycle GEM3 index."""
from pathlib import Path

from .io import atomic, digest, encoded, read_json
from .validation import HistoryError, require


def _signature(path):
    stat = path.stat()
    require(path.is_file() and stat.st_size, f'Пустой или недоступный файл GEM3: {path}')
    return [stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns]


def _identity(path):
    before = _signature(path)
    sha256 = digest(path)
    require(_signature(path) == before, f'Файл изменился при проверке GEM3: {path}')
    return sha256


def executables(tools):
    # Some installations provide no textual version string. Check both
    # executables by content, together with the index format/options contract.
    info = tools['gem3-mapper']
    prefix = Path(info['prefix'])/'bin'
    return dict(indexer_sha256=_identity(prefix/'gem-indexer'),
                mapper_sha256=_identity(prefix/info['command']))


def _manifest(index, ref, tools):
    return dict(format='ngsme.gem3.default.v1', reference_sha256=_identity(Path(ref)),
                index_sha256=_identity(index), index_bytes=index.stat().st_size, **executables(tools))


def record(plan, index, tools_before):
    require(not index.is_symlink(), 'Новый индекс GEM3 не должен быть ссылкой')
    ref = Path(plan['inputs']['reference'])
    metadata = _manifest(index, ref, plan['tools'])
    require(all(metadata.get(key) == value for key, value in tools_before.items()),
            'Программы GEM3 изменились при создании индекса')
    require(_signature(ref) == plan['signatures'][str(ref)], 'Референс изменился при создании индекса GEM3')
    atomic(index.with_suffix('.gem.json'), encoded(metadata, True))


def prepare(cfg, base, ref, tools):
    value = cfg['gem3_index']
    require(cfg['mapper'] == 'gem3-mapper' and isinstance(value, str) and value.strip(),
            'gem3_index допустим только для GEM3 и должен указывать на файл .gem')
    index = (Path(base) / value).resolve()
    sidecar = index.with_suffix('.gem.json')
    require(index.suffix == '.gem' and index.is_file() and sidecar.is_file(),
            'Для повторного использования GEM3 нужны готовый .gem и его .gem.json из NGSMe 0.6.8 или новее')
    signature = _signature(index)
    metadata = read_json(sidecar)
    require(isinstance(metadata, dict) and metadata.get('format') == 'ngsme.gem3.default.v1'
            and metadata.get('index_bytes') == signature[2] and
            metadata == _manifest(index, ref, tools) and signature == _signature(index),
            'Не совпадают индекс GEM3, референс, программы или контрольные суммы')
    return dict(gem3_index=str(index), gem3_index_bytes=signature[2], gem3_index_signature=signature,
                gem3_index_manifest=metadata)


def check_source(plan):
    try:
        unchanged = _signature(Path(plan['gem3_index'])) == plan['gem3_index_signature']
    except OSError as exc:
        raise HistoryError('Исходный индекс GEM3 недоступен') from exc
    require(unchanged, 'Готовый индекс GEM3 изменился после подтверждения плана')


def link(plan, destination):
    check_source(plan)
    index = Path(plan['gem3_index'])
    require(plan['gem3_index_manifest'] == _manifest(index, plan['inputs']['reference'], plan['tools']),
            'Изменился референс, индекс или исполняемый файл GEM3')
    check_source(plan)
    # Cleanup may unlink this private entry but must never follow or modify it.
    destination.symlink_to(index)
