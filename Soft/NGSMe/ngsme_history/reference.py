"""Offline FASTA header metadata; never infer a species from an assembly name.

Read every header (including gzip), with bounded line memory. Missing values
are unknown, conflicting values require a user decision. Sequence validation
remains the mapping preparation step's responsibility.
"""
import argparse
from collections import Counter
import gzip
from pathlib import Path
import re
import sys
import zlib

from .io import atomic, encoded
from .validation import HistoryError, require

MAX_LINE = 65536


def header_fields(header):
    values = {'organism': set(), 'assembly': set()}
    for key, value in re.findall(r'\[(organism|assembly|assembly_name)=([^\]]+)\]', header, re.I):
        values['organism' if key.lower() == 'organism' else 'assembly'].add(value.strip())
    # NCBI genomic descriptions: accession, organism, sequence type, assembly.
    match = re.match(r'[A-Z]{1,6}_?[0-9]+(?:\.[0-9]+)?\s+(.+)', header)
    if match:
        desc = match[1]
        species = re.match(r'(.+?)\s+(?:chromosome|chromosomal|(?:unplaced |unlocalized )?(?:genomic )?(?:scaffold|contig)|'
                           r'mitochondrion|mitochondrial|chloroplast|plastid|plasmid)\b', desc)
        if species and not values['organism']:
            values['organism'].add(species[1])
        assembly = re.search(r',\s*([^,]+?)\s+(?:Primary Assembly|Alternate Assembly)\b', desc)
        if assembly:
            values['assembly'].add(assembly[1])
    # Explicit assembly tokens in GRC and Ensembl DNA headers; no lookup table.
    values['assembly'].update(re.findall(r'\b(?:GRCh|GRCm)[0-9]+(?:\.p[0-9]+)?\b', header))
    values['assembly'].update(re.findall(
        r'(?:^|\s)(?:chromosome|scaffold|supercontig|contig):([^:\s]+):[^:\s]+:[0-9]+:[0-9]+:-?1(?:\s|$)', header))
    for items in values.values():
        for value in items:
            require(value and len(value) <= 1024 and all(ord(c) >= 32 and ord(c) != 127 for c in value),
                    'Недопустимое значение в заголовке FASTA')
    return values


def inspect_reference(path):
    path = Path(path).expanduser().resolve()
    require(path.is_file(), 'Файл отсутствует: ' + str(path))
    counts = {'organism': Counter(), 'assembly': Counter()}
    examples = {'organism': {}, 'assembly': {}}
    headers = 0
    at_start = True
    opener = gzip.open if path.suffix.lower() == '.gz' else open
    with opener(path, 'rb') as stream:
        # readline(size) also supports a whole chromosome on one sequence line.
        while raw := stream.readline(MAX_LINE + 1):
            if at_start and raw.startswith(b'>'):
                require(len(raw) <= MAX_LINE, 'Слишком длинный заголовок FASTA')
                header = raw[1:].rstrip(b'\r\n').decode('utf-8')
                require(header.strip(), 'Пустой заголовок FASTA')
                headers += 1
                for field, values in header_fields(header).items():
                    for value in values:
                        counts[field][value] += 1
                        examples[field].setdefault(value, header)
                    require(len(counts[field]) <= 1024, 'Слишком много разных значений метаданных FASTA')
            elif headers == 0:
                require(not raw.strip(), 'FASTA должен начинаться с заголовка >')
            at_start = raw.endswith(b'\n')
    require(headers > 0, 'В FASTA не найдено заголовков')
    result = {'schema_version': '1.0.0', 'reference': str(path), 'source': 'fasta_headers',
              'headers_scanned': headers, 'fields': {}, 'warnings': []}
    for field, candidates in counts.items():
        status = 'detected' if len(candidates) == 1 else ('conflict' if candidates else 'missing')
        result['fields'][field] = {
            'status': status, 'value': next(iter(candidates)) if status == 'detected' else None,
            'candidates': [{'value': value, 'headers': count, 'example': examples[field][value]}
                           for value, count in sorted(candidates.items())]}
        if status == 'missing':
            result['warnings'].append(f'{field}: в заголовках нет распознаваемых сведений; требуется ручной ввод.')
        elif status == 'conflict':
            result['warnings'].append(f'{field}: противоречивые значения; автоматическое заполнение отключено.')
        elif next(iter(candidates.values())) < headers:
            result['warnings'].append(f'{field}: сведения указаны не во всех заголовках.')
    result['limitations'] = ['Заголовки не доказывают соответствие последовательностей заявленной сборке.',
                            'Имя файла и имя каталога не используются для определения организма или сборки.']
    return result


def main(argv=None):
    p = argparse.ArgumentParser(description='Read organism and assembly from FASTA headers offline')
    p.add_argument('--reference', required=True)
    p.add_argument('--base', type=Path, default=Path.cwd())
    p.add_argument('--output', type=Path)
    args = p.parse_args(argv)
    try:
        path = args.base / Path(args.reference).expanduser()
        require(args.output is None or args.output.resolve() != path.resolve(), 'Выход совпадает с FASTA')
        result = inspect_reference(path)
        if args.output:
            atomic(args.output, encoded(result, True))
        else:
            sys.stdout.write(encoded(result, True).decode('utf-8'))
        return 0
    except (HistoryError, OSError, UnicodeError, EOFError, zlib.error) as error:
        print('FASTA: ' + str(error), file=sys.stderr)
        return 2


if __name__ == '__main__':
    sys.exit(main())
