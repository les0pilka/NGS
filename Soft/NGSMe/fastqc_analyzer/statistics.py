"""Optional execution statistics. The FastQC analyzer itself never needs FASTQ."""
import gzip
import hashlib
from pathlib import Path

from .errors import ArgumentError, ReportError
from .config import read_json


def file_hash(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(1024*1024), b''): h.update(block)
    return h.hexdigest()


def count_file(path):
    path = Path(path).resolve()
    if not path.is_file(): raise ArgumentError('FASTQ отсутствует: ' + str(path))
    stamp = path.stat()
    counts, bases, lengths, names = 0, 0, {}, hashlib.sha256()
    try:
        with (gzip.open if path.suffix == '.gz' else open)(path, 'rb') as f:
            while header := f.readline():
                seq, plus, qual = f.readline(), f.readline(), f.readline()
                if not header.startswith(b'@') or not plus.startswith(b'+') or not all(x.endswith(b'\n') for x in (header, seq, plus, qual)):
                    raise ValueError('неполная запись FASTQ')
                seq, qual = seq.rstrip(b'\r\n'), qual.rstrip(b'\r\n')
                if not seq or set(seq.upper())-set(b'ACGTNRYKMSWBDHV') or len(seq) != len(qual) or any(q < 33 or q > 126 for q in qual):
                    raise ValueError('некорректные последовательность или качество')
                name = header.split()[0][1:]
                if name.endswith((b'/1', b'/2')): name = name[:-2]
                if not name: raise ValueError('пустой идентификатор FASTQ')
                names.update(len(name).to_bytes(8, 'big')); names.update(name)
                counts += 1; bases += len(seq); lengths[str(len(seq))] = lengths.get(str(len(seq)), 0) + 1
        digest = file_hash(path)
        if (stamp.st_size, stamp.st_mtime_ns) != (path.stat().st_size, path.stat().st_mtime_ns):
            raise ValueError('вход изменился во время подсчёта')
    except (OSError, EOFError, ValueError) as e:
        raise ReportError(f'{path}: {e}') from e
    return {'path': str(path), 'sha256': digest, 'size_bytes': stamp.st_size, 'reads': counts,
            'bases': bases, 'lengths': lengths, 'ordered_ids_sha256': names.hexdigest(),
            'method': 'streaming FASTQ records; exact integer counts; SHA256 ordered IDs'}


def count_dataset(manifest):
    path = Path(manifest)
    value = read_json(path)
    if value.get('schema_version') != '1.0.0' or value.get('mode') not in ('se', 'pe') or not value.get('dataset_id'):
        raise ArgumentError('Некорректный manifest набора чтений')
    roles = value.get('roles', {})
    required = {'SE'} if value['mode'] == 'se' else {'R1', 'R2'}
    allowed = required | ({'unpaired_R1', 'unpaired_R2', 'singletons'} if value['mode']=='pe' else set())
    if not required <= roles.keys() or not roles.keys() <= allowed:
        raise ArgumentError('Несогласованные роли SE/PE')
    paths = {k: (path.resolve().parent / v).resolve() for k, v in roles.items()}
    if len(set(paths.values())) != len(paths): raise ArgumentError('Один файл не может занимать разные роли')
    files = {k: count_file(v) for k, v in paths.items()}
    if value['mode'] == 'pe' and any(files['R1'][key] != files['R2'][key] for key in ('reads', 'ordered_ids_sha256')):
        raise ReportError('R1/R2: различаются идентификаторы, порядок или количество чтений')
    return {'schema_version': '1.0.0', 'dataset_id': value['dataset_id'], 'mode': value['mode'], 'files': files,
            'pairs_verified': value['mode'] == 'pe', 'pairs': files['R1']['reads'] if value['mode'] == 'pe' else None,
            'total_reads': sum(f['reads'] for f in files.values()), 'total_bases': sum(f['bases'] for f in files.values()),
            'qc_scope': sorted(required), 'source_manifest_sha256': file_hash(path)}
