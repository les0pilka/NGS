"""Count VCF records by allele representation, independently of genotype and FILTER."""
import gzip
import hashlib
import os
from pathlib import Path

from .validation import require


def record_class(ref, alt):
    if ',' in alt:
        return 'multiallelic'
    if alt in ('.', '<NON_REF>', '<*>') or alt == ref:
        return 'reference'
    ref, alt = ref.upper(), alt.upper()
    if not ref or not alt or not (ref.isalpha() and alt.isalpha()):
        return 'symbolic'
    start = 0
    end = min(len(ref), len(alt))
    while start < end and ref[start] == alt[start]:
        start += 1
    last = 0
    while last < end - start and ref[-1-last] == alt[-1-last]:
        last += 1
    nr, na = len(ref) - start - last, len(alt) - start - last
    if any(c not in 'ACGT' for c in ref[start:start+nr]+alt[start:start+na]):
        return 'uncertain'
    if nr == 0:
        return 'insertion' if na else 'reference'
    if na == 0:
        return 'deletion'
    if nr == na:
        return 'snv' if nr == 1 else 'substitution'
    return 'complex'


def legacy_spectrum(path, checksum, expected):
    """Read only the registered VCF. Hash compressed bytes before using any legacy evidence."""
    counts = {}
    with Path(path).open('rb') as raw:
        before = os.fstat(raw.fileno())
        digest = hashlib.sha256()
        for block in iter(lambda: raw.read(1024 * 1024), b''):
            digest.update(block)
        require(digest.hexdigest() == checksum, 'Изменилась контрольная сумма VCF')
        raw.seek(0)
        stream = gzip.GzipFile(fileobj=raw) if path.name.lower().endswith('.gz') else raw
        with stream:
            for line in stream:
                if line.startswith(b'#'):
                    continue
                fields = line.rstrip(b'\r\n').split(b'\t', 5)
                require(len(fields) == 6, 'Неполная строка VCF')
                category = record_class(fields[3].decode('ascii'), fields[4].decode('ascii'))
                counts[category] = counts.get(category, 0) + 1
            after = os.fstat(raw.fileno())
        require(before.st_mtime_ns == after.st_mtime_ns and before.st_size == after.st_size,
                'VCF изменился во время чтения')
    require(sum(counts.values()) == expected, 'Число записей VCF расходится с историей')
    return counts
