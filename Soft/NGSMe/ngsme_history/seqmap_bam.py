"""Bounded SeqMap 1.0.13 -> paired BAM with optional single-base indels.

This is a standalone prototype, deliberately not a production mapping preset.
Baseline records have MAPQ 0. An explicit independently validated model can
produce a separate calibrated BAM for reads within its documented domain.
"""
import argparse
from collections import Counter
from dataclasses import dataclass
import gzip
import hashlib
from itertools import zip_longest
import json
import os
from pathlib import Path
import re
import shutil
import signal
import subprocess
import sys
import time
from types import SimpleNamespace

from .io import atomic, digest, encoded, locked, read_json
from .monitor_events import native_argv
from .seqmap import memory_refusal
from .seqmap_indel import POLICY as INDEL_POLICY, resolve as resolve_indel
from .validation import HistoryError, require

VERSION = '0.4.0-prototype'
MAPQ_POLICY = 'conservative-uncalibrated-zero-v1'
COMPLEMENT = str.maketrans('ACGTNacgtn', 'TGCANtgcan')
REFERENCE_BLOCK = 1024 * 1024


def rc(sequence):
    return sequence.translate(COMPLEMENT)[::-1]


def safe_text(value):
    require(value.strip() and len(value) <= 4096 and all(32 <= ord(c) < 127 for c in value), 'Нужен непустой ASCII-текст без TAB/переносов')
    return value


@dataclass(frozen=True)
class Read:
    header: str
    sequence: str
    quality: str

    @property
    def name(self):
        return self.header.split()[0]


def fastq(path):
    opener = gzip.open if str(path).lower().endswith('.gz') else open
    with opener(path, 'rt', encoding='ascii', newline='') as stream:
        ordinal = 0
        while header := stream.readline():
            ordinal += 1
            seq, plus, qual = (stream.readline() for _ in range(3))
            require(header.startswith('@') and plus.startswith('+') and
                    all(s.endswith('\n') for s in (header, seq, plus, qual)),
                    f'{path}: неполная FASTQ-запись {ordinal}')
            header, seq, qual = header[1:].rstrip('\r\n'), seq.rstrip('\r\n'), qual.rstrip('\r\n')
            safe_text(header)
            require(2 <= len(seq) <= 1000 and len(seq) == len(qual), f'{path}: неверная длина записи {ordinal}')
            require(set(seq) <= set('ACGTN'), f'{path}: прототип принимает только A/C/G/T/N в верхнем регистре')
            require(all(33 <= ord(c) <= 126 for c in qual), f'{path}: требуется качество Phred+33')
            yield Read(header, seq, qual)


def pair_key(a, b):
    x, y = a.name, b.name
    if x.endswith('/1') or y.endswith('/2'):
        require(x.endswith('/1') and y.endswith('/2'), 'Несогласованные суффиксы /1 и /2')
        x, y = x[:-2], y[:-2]
    require(x and y, 'Отсутствует имя фрагмента перед суффиксом /1 или /2')
    require(x == y, f'Несогласованные имена пары: {a.name}, {b.name}')
    for read, role in ((a, '1'), (b, '2')):
        pieces = read.header.split()
        if len(pieces) > 1 and re.match(r'^[12]:[YN]:', pieces[1]):
            require(pieces[1][0] == role, 'Перепутаны R1/R2 в заголовках Illumina')
    return x


def pairs(r1, r2):
    for a, b in zip_longest(fastq(r1), fastq(r2)):
        require(a is not None and b is not None, 'Разное число прочтений R1/R2')
        pair_key(a, b)
        yield a, b


def select_pairs(r1, r2, directory, limit, indels=0):
    """Stream synchronized pairs until EOF, or to the explicitly requested test limit."""
    d = Path(directory)
    totals = [0, 0]
    shortest = [1001, 1001]
    longest = [0, 0]
    high_quality = 0
    with (d/'R1.fastq').open('w', encoding='ascii', newline='\n') as f1, \
            (d/'R2.fastq').open('w', encoding='ascii', newline='\n') as f2, \
            (d/'R1.fa').open('w', encoding='ascii', newline='\n') as p1, \
            (d/'R2.fa').open('w', encoding='ascii', newline='\n') as p2:
        count = 0
        for a, b in pairs(r1, r2):
            count += 1
            for role, (read, fq, fa) in enumerate(((a, f1, p1), (b, f2, p2))):
                fq.write(f'@{read.header}\n{read.sequence}\n+\n{read.quality}\n')
                fa.write(f'>probe{count}\n{read.sequence.upper()}\n')
                totals[role] += len(read.sequence)
                shortest[role] = min(shortest[role], len(read.sequence))
                longest[role] = max(longest[role], len(read.sequence))
                high_quality += sum(ord(q)-33 > 70 for q in read.quality)
            if count == limit:
                break
    require(count > 0, 'Пустые входные FASTQ')
    # SeqMap 1.0.13 search_file keeps at least 512 reference bases ahead of
    # the current seed before advancing one base. Longer rematches can silently
    # turn into NM depending on FASTA wrapping. The key is set per native run.
    for role in (0, 1):
        guaranteed = 511 + min(31-indels, shortest[role])-indels
        require(longest[role] <= guaranteed,
                f'R{role+1}: длина {longest[role]} нт превышает проверяемое окно SeqMap 1.0.13 '
                f'({guaranteed} нт при минимальной длине {shortest[role]}). Картирование может пропускать точные совпадения.')
    return dict(pairs=count, reads=2*count, bases=totals, phred_above_70=high_quality,
                sampling='all synchronized pairs' if limit is None else 'first synchronized pairs; technical test, not unbiased sampling', requested_pairs=limit)


def header_starts(block, at_line_start):
    if at_line_start and block.startswith(b'>'):
        yield 0
    marker = block.find(b'\n>')
    while marker >= 0:
        yield marker + 1
        marker = block.find(b'\n>', marker + 2)


class Reference:
    """Random access via FAI; SeqMap's full FASTA headings are kept as lookup keys."""
    def __init__(self, path):
        self.path = Path(path)
        self.index = {}
        for line in Path(str(path)+'.fai').read_text(encoding='ascii').splitlines():
            name, length, offset, bases, width = line.split('\t')[:5]
            require(name not in self.index, 'Повторное имя FASTA')
            self.index[name] = tuple(map(int, (length, offset, bases, width)))
        self.headings = {}
        sha = hashlib.sha256()
        # Hash every byte and find all line-start headings in the same pass.
        # A second handle reads the heading even when it spans two blocks or
        # is separated from the indexed sequence by an empty line.
        with self.path.open('rb') as stream, self.path.open('rb') as headers:
            offset = 0
            at_line_start = True
            while block := stream.read(REFERENCE_BLOCK):
                sha.update(block)
                for pos in header_starts(block, at_line_start):
                    headers.seek(offset + pos)
                    line = headers.readline(4099)
                    require(b'\r' not in line, 'Для SeqMap необходим референс с переносами LF')
                    full = safe_text(line[1:].removesuffix(b'\n').decode('ascii'))
                    name = full.split()[0]
                    require(name in self.index and full not in self.headings, 'Несогласованный индекс FASTA')
                    require(re.fullmatch(r'[!-)+-<>-~][!-~]*', name) is not None, 'Имя FASTA непригодно для SAM')
                    self.headings[full] = name
                at_line_start = block.endswith(b'\n')
                offset += len(block)
        require(self.index and list(self.headings.values()) == list(self.index), 'Пустой или несогласованный индекс FASTA')
        self.sha256 = sha.hexdigest()
        self.stream = self.path.open('rb')

    def close(self):
        self.stream.close()

    def fetch(self, name, start, length):
        total, offset, bases, width = self.index[name]
        require(bases > 0 and 0 <= start and start+length <= total, 'Выравнивание вне референса')
        begin = offset + start//bases*width + start % bases
        last = start + length - 1
        end = offset + last//bases*width + last % bases + 1
        self.stream.seek(begin)
        seq = self.stream.read(end-begin).replace(b'\n', b'').replace(b'\r', b'').decode('ascii').upper()
        require(len(seq) == length, 'FAI не соответствует FASTA')
        return seq


@dataclass
class Hit:
    status: str
    counts: tuple
    reason: str
    name: str = '*'
    position: int = 0
    reverse: bool = False
    nm: int = 0
    md: str = ''
    cigar: str = ''
    ref_span: int = 0

    @property
    def mapped(self):
        return self.reason == 'unique_best'

    def span(self, read):
        return self.ref_span or len(read.sequence)

    def sam_cigar(self, read):
        return (self.cigar or f'{len(read.sequence)}M') if self.mapped else '*'


def mismatch_tags(sequence, reference):
    md, run, nm = [], 0, 0
    for a, b in zip(sequence.upper(), reference.upper()):
        if a == b and a in 'ACGT':
            run += 1
        else:
            md.extend((str(run), b)); run = 0; nm += 1
    md.append(str(run))
    return nm, ''.join(md)


def parse_eland(line, ordinal, read, mismatches, reference, indels=0):
    require(line.endswith('\n'), 'Оборванная строка ELAND')
    f = line.rstrip('\n').split('\t')
    base = 4 + mismatches
    require(len(f) in (base, base+3), 'Неверное число полей ELAND 2')
    require(f[0] == f'probe{ordinal}' and f[1] == read.sequence.upper(), 'ELAND не соответствует входному прочтению/порядку')
    require(all(re.fullmatch(r'[0-9]+', x) for x in f[3:base]), 'Некорректные счётчики ELAND')
    counts = tuple(map(int, f[3:base]))
    best = next((i for i, n in enumerate(counts) if n), None)
    expected = 'NM' if best is None else ('U' if counts[best] == 1 else 'R') + str(best)
    require(f[2] == expected, 'Статус ELAND противоречит счётчикам')
    unique = expected.startswith('U')
    require(len(f) == base + (3 if unique else 0), 'Потеря или неожиданные координаты ELAND')
    reason = 'no_match' if best is None else ('unique_best' if unique else 'ambiguous_best')
    hit = Hit(expected, counts, reason)
    if not unique:
        return hit
    heading, pos, strand = f[base:]
    require(heading in reference.headings and pos.isdecimal() and int(pos) > 0 and strand in ('F', 'R'),
            'Некорректная координата/ориентация ELAND')
    hit.name = reference.headings[heading]; hit.position = int(pos); hit.reverse = strand == 'R'
    length = len(read.sequence)
    require(hit.position <= reference.index[hit.name][0], 'Координата за пределами контига')
    if indels:
        if set(read.sequence)-set('ACGT'):
            hit.reason='ambiguous_bases'
            return hit
        width=min(length+1,reference.index[hit.name][0]-hit.position+1)
        oriented=rc(read.sequence) if hit.reverse else read.sequence
        edit,hit.reason=resolve_indel(oriented,reference.fetch(hit.name,hit.position-1,width),best)
        if edit is not None:
            require(edit.nm==best,'Восстановленное расстояние отличается от ELAND2')
            hit.cigar,hit.md,hit.ref_span,hit.nm=edit.cigar,edit.md,edit.span,edit.nm
        return hit
    if hit.position-1+length > reference.index[hit.name][0]:
        hit.reason = 'boundary_truncated'
        return hit
    if set(read.sequence.upper()) - set('ACGT'):
        hit.reason = 'ambiguous_bases'
        return hit
    ref_seq = reference.fetch(hit.name, hit.position-1, length)
    if set(ref_seq) - set('ACGT'):
        hit.reason = 'ambiguous_reference_bases'
        return hit
    oriented = rc(read.sequence) if hit.reverse else read.sequence
    hit.nm, hit.md = mismatch_tags(oriented, ref_seq)
    require(hit.nm == best, f'Расстояние SeqMap не совпало с проверкой FASTA: probe{ordinal}')
    return hit


def alignments(directory, reference, mismatches, indels=0):
    d = Path(directory)
    with (d/'R1.eland').open(encoding='ascii') as e1, (d/'R2.eland').open(encoding='ascii') as e2:
        for ordinal, (a, b) in enumerate(pairs(d/'inputs/R1.fastq', d/'inputs/R2.fastq'), 1):
            yield ordinal, a, b, parse_eland(e1.readline(), ordinal, a, mismatches, reference,indels), \
                parse_eland(e2.readline(), ordinal, b, mismatches, reference,indels)
        require(not e1.read(1) and not e2.read(1), 'Лишние строки ELAND')


def fragment_length(a, b, h1, h2):
    if not (h1.mapped and h2.mapped and h1.name == h2.name and h1.reverse != h2.reverse):
        return None
    forward, backward = (h2, h1) if h1.reverse else (h1, h2)
    if forward.position > backward.position:
        return None
    return max(h1.position+h1.span(a), h2.position+h2.span(b)) - min(h1.position, h2.position)


def median_counts(counts, total):
    """Exact median of a frequency table, including the mean of the two middle values."""
    lower,upper=(total-1)//2,total//2
    before=0
    for value,freq in sorted(counts.items()):
        if before<=lower<before+freq: first=value
        if before<=upper<before+freq: return (first+value)/2
        before+=freq
    raise ValueError('Пустое или противоречивое распределение длин')


def summarize(directory, reference, mismatches, indels=0):
    counters = [Counter(), Counter()]; lengths = Counter(); total_matches = 0; rows = 0
    edit_counts=Counter()
    for _, a, b, h1, h2 in alignments(directory, reference, mismatches, indels):
        for i, h in enumerate((h1, h2)):
            counters[i][h.reason] += 1
            if indels and h.mapped:
                edit_counts['insertion' if 'I' in h.cigar else 'deletion' if 'D' in h.cigar else 'ungapped']+=1
        n = fragment_length(a, b, h1, h2)
        if n is not None:
            lengths[n]+=1
        total_matches += sum(h1.counts)+sum(h2.counts); rows += 2
    total=sum(lengths.values())
    model = dict(policy='fr-median-6scaledmad-v1', calibrated_mapping_confidence=False,
                 observations=total, minimum_observations=100, supported=False)
    if total >= 100:
        med=median_counts(lengths,total)
        deviations=Counter()
        for value,freq in lengths.items(): deviations[abs(value-med)]+=freq
        mad=median_counts(deviations,total)
        model.update(supported=True, median=med, mad=mad,
                     minimum=max(1, int(med-6*1.4826*mad)), maximum=int(med+6*1.4826*mad))
    result=dict(R1=dict(counters[0]), R2=dict(counters[1]), fragment_model=model,
                native_match_count=total_matches, eland_records=rows)
    if indels:
        result['mapped_edit_types']=dict(edit_counts)
    return result


def sam_pair(ordinal, a, b, h1, h2, dataset, rg, model):
    original = pair_key(a, b)
    qname = f'{dataset}:{ordinal}:{original}'
    if len(qname) > 254 or '@' in original:
        qname = f'{dataset}:{ordinal}:sha256:{hashlib.sha256(original.encode()).hexdigest()}'
    size = fragment_length(a, b, h1, h2)
    proper = size is not None and model['supported'] and model['minimum'] <= size <= model['maximum']
    result = []
    for mate, read, hit, other, other_read in ((1, a, h1, h2, b), (2, b, h2, h1, a)):
        flag = 1 | (64 if mate == 1 else 128)
        if proper: flag |= 2
        if not hit.mapped: flag |= 4
        if not other.mapped: flag |= 8
        if hit.mapped and hit.reverse: flag |= 16
        if other.mapped and other.reverse: flag |= 32
        # Preserve Illumina instrument QC flag, independently of mapping outcome.
        pieces = read.header.split()
        if len(pieces) > 1 and re.match(r'^[12]:Y:', pieces[1]): flag |= 512
        name = hit.name if hit.mapped else (other.name if other.mapped else '*')
        pos = hit.position if hit.mapped else (other.position if other.mapped else 0)
        other_name = other.name if other.mapped else name
        pnext = other.position if other.mapped else pos
        rnext = '=' if name != '*' and name == other_name else other_name
        tlen = 0
        if hit.mapped and other.mapped and hit.name == other.name:
            span = max(hit.position+hit.span(read), other.position+other.span(other_read))-min(hit.position, other.position)
            # For equal starts use end, orientation, then mate as a deterministic tie break.
            first = (hit.position, hit.position+hit.span(read), hit.reverse, mate)
            second = (other.position, other.position+other.span(other_read), other.reverse, 3-mate)
            tlen = span if first < second else -span
        seq = rc(read.sequence) if hit.mapped and hit.reverse else read.sequence
        qual = read.quality[::-1] if hit.mapped and hit.reverse else read.quality
        cigar = hit.sam_cigar(read)
        fields = [qname, str(flag), name, str(pos), '0', cigar, rnext, str(pnext), str(tlen), seq, qual]
        fields += [f'RG:Z:{rg}', f'zi:Z:{dataset}', f'zq:Z:{read.name}', f'zh:Z:{read.header}',
                   f'zo:i:{ordinal}', f'zs:Z:{hit.status}', f'zr:Z:{hit.reason}',
                   'zc:B:i,'+','.join(map(str, hit.counts))]
        if hit.mapped: fields += [f'NM:i:{hit.nm}', f'MD:Z:{hit.md}']
        if hit.mapped or other.mapped:
            fields += [f'MC:Z:{other.sam_cigar(other_read)}']
        if other.mapped: fields += ['MQ:i:0']
        result.append(fields)
    return result


def fingerprint_add(value, fields):
    # Sorting may change PG. Compare all eleven core fields plus every tag we own.
    keep = sorted(x for x in fields[11:] if x[:3] in ('RG:', 'zi:', 'zq:', 'zh:', 'zo:', 'zs:', 'zr:', 'zc:', 'NM:', 'MD:', 'MC:', 'MQ:'))
    h = int.from_bytes(hashlib.sha256('\t'.join(fields[:11]+keep).encode()).digest(), 'big')
    value['records'] += 1; value['sum'] = (value['sum']+h) % (1 << 256); value['xor'] ^= h


class Processes:
    def __init__(self, directory, timeout):
        self.d = Path(directory); self.timeout = timeout; self.items = []; self.children = []

    def start(self, label, argv, **kwargs):
        err = (self.d/'logs'/f'{label}.stderr.log').open('wb')
        out = None
        if 'stdout' not in kwargs:
            out = (self.d/'logs'/f'{label}.stdout.log').open('wb'); kwargs['stdout'] = out
        actual = list(map(str, argv))
        if Path('/usr/bin/time').is_file():
            actual = ['/usr/bin/time', '-v', '-o', str(self.d/'logs'/f'{label}.resources.txt'), *actual]
        print(f'[{label}] запуск', file=sys.stderr, flush=True)
        try:
            p = subprocess.Popen(native_argv(actual), stderr=err, start_new_session=True, **kwargs)
        finally:
            err.close()
            if out: out.close()
        self.children.append(p)
        self.items.append(dict(label=label, argv=list(map(str, argv)), executed_argv=actual,
                               started=time.time(), pid=p.pid, exit_code=None))
        atomic(self.d/'commands.json', encoded(self.items, True))
        return p

    def wait(self, children):
        deadline = time.monotonic()+self.timeout if self.timeout is not None else float('inf'); update = time.monotonic()
        while True:
            completed = [p for p in children if p.poll() is not None]
            for p in completed:
                if p.returncode:
                    self.record(p)
                    label = next(item['label'] for item in reversed(self.items) if item['pid'] == p.pid)
                    stderr = self.d/'logs'/f'{label}.stderr.log'
                    message = f'{label}: код {p.returncode}'
                    if label.startswith('seqmap-'):
                        stdout = self.d/'logs'/f'{label}.stdout.log'
                        reason = memory_refusal(stdout, stderr)
                        if reason:
                            raise HistoryError(f'{label}: недостаточно памяти ({reason}). Журнал: {stdout}')
                        message += f'. Вывод: {stdout}'
                    raise HistoryError(f'{message}. Журнал ошибок: {stderr}')
            if len(completed) == len(children):
                break
            require(time.monotonic() < deadline, 'Превышен лимит времени этапа')
            if time.monotonic()-update > 15:
                print('Работа продолжается; журналы: '+str(self.d/'logs'), file=sys.stderr, flush=True)
                update = time.monotonic()
            time.sleep(0.1)
        for p in children:
            self.record(p)

    def record(self, p):
        item = next(x for x in reversed(self.items) if x['pid'] == p.pid)
        if item['exit_code'] is None: item.update(exit_code=p.returncode, finished=time.time())
        atomic(self.d/'commands.json', encoded(self.items, True))

    def command(self, label, argv):
        p = self.start(label, argv); self.wait([p])

    def stop(self):
        for p in self.children:
            if p.poll() is None:
                try: os.killpg(p.pid, signal.SIGTERM)
                except ProcessLookupError: pass
        for p in self.children:
            try: p.wait(timeout=3)
            except subprocess.TimeoutExpired:
                try: os.killpg(p.pid, signal.SIGKILL)
                except ProcessLookupError: pass
                p.wait()
            self.record(p)


def stat_signature(path):
    s = Path(path).stat()
    return dict(bytes=s.st_size, mtime_ns=s.st_mtime_ns, inode=s.st_ino, device=s.st_dev)


def verify_bam(runner, samtools, path, reference, expected, rg, sample):
    p = runner.start('verify-bam', [samtools, 'view', '-h', path], stdout=subprocess.PIPE, text=True)
    observed = dict(records=0, sum=0, xor=0); groups = {}; sequences = {}; prev = (-1, -1)
    order = {name:i for i, name in enumerate(reference.index)}
    metrics = Counter()
    for line in p.stdout:
        f = line.rstrip('\n').split('\t')
        if f[0] == '@SQ':
            tags = dict(x.split(':', 1) for x in f[1:]); sequences[tags['SN']] = int(tags['LN']); continue
        if f[0] == '@RG':
            tags = dict(x.split(':', 1) for x in f[1:]); groups[tags['ID']] = tags['SM']; continue
        if f[0].startswith('@'): continue
        require(len(f) >= 11, 'Неполная запись BAM')
        flag, pos, q = int(f[1]), int(f[3]), int(f[4])
        coordinate = (order[f[2]], pos) if f[2] != '*' else (len(order), 0)
        require(coordinate >= prev, 'BAM не отсортирован'); prev = coordinate
        require(q == 0, 'Непредусмотренная оценка MAPQ')
        metrics['paired_records'] += bool(flag & 1)
        metrics['mapped_records'] += not bool(flag & 4)
        metrics['proper_pair_records'] += bool(flag & 2)
        metrics['mapq_ge_20'] += q >= 20
        metrics['mapq_255'] += q == 255
        fingerprint_add(observed, f)
    p.stdout.close(); runner.wait([p])
    require(sequences == {k:v[0] for k,v in reference.index.items()} and groups == {rg:sample}, 'Неверный заголовок BAM')
    require(observed == expected, 'Записи BAM изменились при обработке samtools')
    return dict(full_decode=True, core_fields_and_provenance_verified=True, fingerprint=observed, **metrics)


def convert_to_bam(a, directory, reference, runner, selection):
    """Convert existing native ELAND files. No mapper execution or MAPQ invention.

    Mate fields are explicit. In particular, TLEN is the outer aligned span,
    including discordant same-strand pairs; fixmate's 5'-distance convention can
    differ for these cases. Sorting must preserve these already validated fields.
    """
    d = Path(directory)
    indels=getattr(a,'indels',0)
    metrics = summarize(d, reference, a.mismatches, indels)
    atomic(d/'alignment-summary.json', encoded(metrics, True))
    sort = runner.start('sort', [a.samtools, 'sort', '-m', f'{a.sort_memory_mb}M', '-@', '0', '-l', '1',
                                '-T', d/'temporary/sort', '-o', d/'.pending.bam', '-'], stdin=subprocess.PIPE)
    expected = dict(records=0, sum=0, xor=0)
    def write(line): sort.stdin.write((line+'\n').encode('ascii'))
    write('@HD\tVN:1.6\tSO:unsorted\tGO:query')
    for name, values in reference.index.items(): write(f'@SQ\tSN:{name}\tLN:{values[0]}')
    write(f'@RG\tID:{a.read_group}\tSM:{a.sample_id}\tLB:{a.library_id}\tPL:ILLUMINA')
    write('@PG\tID:seqmap\tPN:SeqMap\tVN:1.0.13')
    write(f'@PG\tID:ngsme-seqmap-bam\tPN:ngsme-seqmap-bam\tVN:{VERSION}\tPP:seqmap')
    write('@CO\tMAPQ=0; no calibrated mapping confidence; not ready for variant calling')
    for ordinal, aa, bb, h1, h2 in alignments(d, reference, a.mismatches, indels):
        for fields in sam_pair(ordinal, aa, bb, h1, h2, a.dataset_id, a.read_group, metrics['fragment_model']):
            fingerprint_add(expected, fields); write('\t'.join(fields))
    sort.stdin.close(); runner.wait([sort])
    runner.command('quickcheck', [a.samtools, 'quickcheck', '-v', d/'.pending.bam'])
    verification = verify_bam(runner, a.samtools, d/'.pending.bam', reference, expected, a.read_group, a.sample_id)
    require(expected['records'] == selection['reads'], 'Потеря прочтений')
    runner.command('index', [a.samtools, 'index', '-b', d/'.pending.bam'])
    return metrics, verification


def publish_bam(a,d,reference,runner,initial,live_inputs=None):
    selection=initial['selection']
    metrics,verification=convert_to_bam(a,d,reference,runner,selection)
    for path,signature in (live_inputs or {}).items():
        require(stat_signature(path)==signature,'Изменился исходный файл: '+path)
    for relative,sha in initial['frozen_input_sha256'].items():
        require(digest(d/relative)==sha,'Изменился замороженный вход: '+relative)
    require(digest(reference.path)==initial['reference_sha256'],'Изменился полный референс')
    for role,signature in initial['native_outputs'].items():
        require(digest(d/f'{role}.eland')==signature['sha256'],'Изменился компактный ELAND2')
    os.replace(d/'.pending.bam',d/'alignments.bam')
    os.replace(d/'.pending.bam.bai',d/'alignments.bam.bai')
    initial.update(status='succeeded',prototype_version=VERSION,alignments=metrics,verification=verification,
        mapq_histogram={'0':selection['reads']},strelka_tier1_candidate_reads=0,
        calling_blockers=['No calibrated MAPQ; all MAPQ=0, below Strelka tier1 threshold 20.',
                         'Small prefix of WGS reads is a technical test, not adequate coverage for biological calling.'],
        artifacts={p.name:dict(bytes=p.stat().st_size,sha256=digest(p)) for p in
                   (d/'alignments.bam',d/'alignments.bam.bai',d/'R1.eland',d/'R2.eland')})
    if getattr(a,'indels',0):initial['edit_policy']=INDEL_POLICY
    atomic(d/'report.json',encoded(initial,True))


def reuse_native(source, output, samtools):
    """Rebuild from a verified compact search while preserving its original run."""
    source, output = Path(source).resolve(), Path(output).resolve()
    report = read_json(source / 'report.json')
    require(report['status'] in ('succeeded', 'native_ready'), 'Исходный поиск не завершён')
    frozen = {f'inputs/{role}.{ext}' for role in ('R1', 'R2') for ext in ('fa', 'fastq')}
    require(set(report['frozen_input_sha256']) == frozen and set(report['native_outputs']) == {'R1', 'R2'},
            'Исходный компактный поиск неполон')
    commands = [entry for entry in read_json(source / 'commands.json')
                if entry['label'] in ('faidx', 'seqmap-R1', 'seqmap-R2')]
    require(len(commands) == 3 and all(entry['exit_code'] == 0 for entry in commands), 'Неполный журнал поиска')
    require(not output.exists() and source not in output.parents, 'Для нового BAM нужен отдельный свободный каталог')
    output.mkdir(parents=True)
    for folder in ('inputs', 'logs', 'temporary'):
        (output / folder).mkdir()
    for name in sorted(frozen | {'R1.eland', 'R2.eland', 'inputs/reference.fa.fai'}):
        shutil.copyfile(source / name, output / name)
    os.symlink((source / 'inputs/reference.fa').resolve(strict=True), output / 'inputs/reference.fa')
    for entry in commands:
        for log in (source / 'logs').glob(entry['label'] + '.*'):
            if log.is_file():
                shutil.copyfile(log, output / 'logs' / log.name)
    keep = ('schema_version', 'settings', 'inputs', 'selection', 'mapq_policy', 'mapq_calibrated',
            'tools', 'reference_sha256', 'frozen_input_sha256', 'native_outputs')
    manifest = {key: report[key] for key in keep}
    manifest.update(status='native_ready', calling_ready=False, prototype_version=VERSION,
                    reused_native_from={'run': str(source), 'report_sha256': digest(source / 'report.json')})
    atomic(output / 'commands.json', encoded(commands, True))
    atomic(output / 'report.json', encoded(manifest, True))
    return finish(output, samtools)


def finish(directory,samtools):
    d=Path(directory).resolve()
    require((d/'report.json').is_file(),'Нет отчёта нативного этапа')
    with locked(d/'.finish.lock'):
        report=read_json(d/'report.json')
        require(report['status']=='native_ready','Требуется завершённый нативный этап --native-only')
        a=SimpleNamespace(**report['settings'])
        require(a.indels in (0,1) and a.indels<=a.mismatches<=5 and (a.max_pairs is None or 1<=a.max_pairs<=100000),
                'Некорректные настройки завершённого поиска')
        for key in ('sample_id','dataset_id','library_id','read_group'):
            safe_text(getattr(a,key))
        a.samtools=shutil.which(str(samtools))
        require(a.samtools and digest(a.samtools)==report['tools']['samtools']['sha256'],'Нужен исходный SAMtools')
        require(set(report['native_outputs'])=={'R1','R2'} and set(report['frozen_input_sha256'])==
                {f'inputs/{role}.{ext}' for role in ('R1','R2') for ext in ('fa','fastq')},'Неполные исходные файлы')
        runner=Processes(d,a.timeout)
        runner.items=read_json(d/'commands.json')
        for role in ('R1','R2'):
            require(digest(d/f'{role}.eland')==report['native_outputs'][role]['sha256'],'Изменился исходный ELAND2')
            native=[c for c in runner.items if c['label']=='seqmap-'+role]
            require(len(native)==1 and native[0]['exit_code']==0
                    and native[0]['argv'][1]==str(a.mismatches)
                    and native[0]['argv'][5:]==['/eland:2','/output_top_matches:2',f'/allow_insdel:{a.indels}',
                                                f'/available_memory:{a.seqmap_memory_mb}'],
                    'Параметры и журнал ELAND2 расходятся')
        reference=Reference(d/'inputs/reference.fa')
        try:
            require(reference.sha256==report['reference_sha256'],'Изменился референс нативного запуска')
            publish_bam(a,d,reference,runner,report)
        except BaseException:
            runner.stop()
            raise
        finally:
            reference.close()
    print(json.dumps(dict(output_dir=str(d),status='succeeded',reads=report['selection']['reads'])))
    return 0


def run(a, *, emit_completion=True):
    require(sys.platform.startswith('linux'), 'Запуск прототипа поддерживается в Linux/WSL')
    require(a.indels in (0,1) and a.indels<=a.mismatches, 'Допустимы --indels 0 или 1 в пределах общего числа правок')
    require(a.max_pairs is None or 1 <= a.max_pairs <= 100000, '--max-pairs: от 1 до 100000; --all-pairs обрабатывает весь файл')
    require(0 <= a.mismatches <= 5 and a.processes in (1, 2), 'Некорректный предел ошибок/процессов')
    require(a.seqmap_memory_mb >= 64 and a.sort_memory_mb >= 32 and (a.timeout is None or a.timeout >= 1), 'Некорректные лимиты ресурсов')
    for field in ('sample_id', 'library_id', 'dataset_id', 'read_group'):
        value = safe_text(getattr(a, field))
        require(not any(c.isspace() for c in value) and len(value) <= 64, f'Некорректный {field}')
        if field == 'dataset_id':
            require('@' not in value, 'dataset_id не должен содержать @ (ограничение QNAME SAM)')
    a.r1, a.r2, a.reference = (Path(x).resolve() for x in (a.r1, a.r2, a.reference))
    require(a.r1 != a.r2 and all(x.is_file() for x in (a.r1, a.r2, a.reference)), 'Проверьте пути R1/R2/FASTA')
    require(not str(a.reference).lower().endswith('.gz'), 'Нужен полный несжатый FASTA')
    for name in ('seqmap', 'samtools'):
        exe = shutil.which(getattr(a, name)); require(exe, f'Не найден {name}'); setattr(a, name, str(Path(exe).resolve()))
    available = int(next(x.split()[1] for x in Path('/proc/meminfo').read_text().splitlines() if x.startswith('MemAvailable:')))*1024
    require((a.seqmap_memory_mb*a.processes+a.sort_memory_mb+1024)*1024**2 < available, 'Недостаточно RAM с резервом 1 ГиБ')
    d = Path(a.output_dir).resolve(); require(not d.exists(), 'Каталог результата уже существует; укажите новый')
    d.mkdir(parents=True); (d/'inputs').mkdir(); (d/'logs').mkdir(); (d/'temporary').mkdir()
    runner = Processes(d, a.timeout); reference = None
    before = {str(p):stat_signature(p) for p in (a.r1, a.r2, a.reference)}
    initial = dict(schema_version='1.0.0', prototype_version=VERSION, status='running', calling_ready=False,
                   settings={k:str(v) if isinstance(v, Path) else v for k,v in vars(a).items()}, inputs=before,
                   mapq_policy=MAPQ_POLICY, mapq_calibrated=False)
    atomic(d/'report.json', encoded(initial, True))
    try:
        free = shutil.disk_usage(d).free
        require(free > 2*1024**3, 'Недостаточно места для ограниченного прототипа: нужен резерв 2 ГиБ')
        selection = select_pairs(a.r1, a.r2, d/'inputs', a.max_pairs,a.indels)
        frozen = {str(p.relative_to(d)):digest(p) for p in (d/'inputs').iterdir()}
        os.symlink(a.reference, d/'inputs/reference.fa')
        runner.command('faidx', [a.samtools, 'faidx', d/'inputs/reference.fa'])
        reference = Reference(d/'inputs/reference.fa')
        reference_hash = reference.sha256
        require(max(v[0] for v in reference.index.values()) < 2**29, 'BAI прототипа не поддерживает контиги >=512 Мб')
        require('1.0.13' in ' '.join(p.name for p in Path(a.seqmap).parent.parent.glob('conda-meta/seqmap-*.json')),
                'Требуется проверенный Conda SeqMap 1.0.13')
        children = []
        for role in ('R1', 'R2'):
            argv = [a.seqmap, str(a.mismatches), d/f'inputs/{role}.fa', d/'inputs/reference.fa', d/f'{role}.eland',
                    '/eland:2', '/output_top_matches:2', f'/allow_insdel:{a.indels}', f'/available_memory:{a.seqmap_memory_mb}']
            children.append(runner.start('seqmap-'+role, argv))
            if a.processes == 1: runner.wait([children[-1]])
        runner.wait(children)
        # Retain the completed native stage before conversion can fail.
        initial.update(selection=selection, reference_sha256=reference_hash, frozen_input_sha256=frozen,
                       tools={name:dict(path=getattr(a,name),sha256=digest(getattr(a,name))) for name in ('seqmap','samtools')},
                       native_outputs={role:dict(sha256=digest(d/f'{role}.eland'), bytes=(d/f'{role}.eland').stat().st_size)
                                       for role in ('R1', 'R2')})
        if getattr(a,'native_only',False):
            for path,signature in before.items():
                require(stat_signature(path)==signature,'Изменён вход нативного запуска: '+path)
            initial['status']='native_ready'
            atomic(d/'report.json',encoded(initial,True))
            print(json.dumps(dict(output_dir=str(d),status='native_ready',reads=selection['reads'])))
            return 0
        atomic(d/'report.json', encoded(initial, True))
        publish_bam(a,d,reference,runner,initial,before)
        if emit_completion:
            print(json.dumps(dict(output_dir=str(d), status='succeeded', calling_ready=False, reads=selection['reads'])))
        return 0
    except BaseException as e:
        runner.stop()
        initial.update(status='cancelled' if isinstance(e, KeyboardInterrupt) else 'failed', error=str(e))
        atomic(d/'report.json', encoded(initial, True))
        raise
    finally:
        if reference is not None: reference.close()


def main(argv=None):
    argv=sys.argv[1:] if argv is None else argv
    if argv[:1] in (['finish'], ['reuse-native']):
        p=argparse.ArgumentParser(description='Построить BAM из сохранённого компактного ELAND2')
        p.add_argument('--run',type=Path,required=True);p.add_argument('--samtools',default='samtools')
        if argv[0]=='reuse-native':
            p.add_argument('--output-dir',type=Path,required=True,help='Новый каталог результата')
        args=p.parse_args(argv[1:])
        try:
            if argv[0]=='reuse-native':
                return reuse_native(args.run,args.output_dir,args.samtools)
            return finish(args.run,args.samtools)
        except KeyboardInterrupt:
            return 130
        except (OSError,ValueError,KeyError,TypeError,subprocess.SubprocessError) as exc:
            print('Ошибка SeqMap → BAM: '+str(exc),file=sys.stderr)
            return 2
    p = argparse.ArgumentParser(description=__doc__)
    for field in ('r1', 'r2', 'reference', 'output-dir', 'sample-id', 'library-id'):
        p.add_argument('--'+field, required=True)
    p.add_argument('--dataset-id', default='D1'); p.add_argument('--read-group', default='RG1')
    p.add_argument('--seqmap', default='seqmap'); p.add_argument('--samtools', default='samtools')
    limit = p.add_mutually_exclusive_group(required=True)
    limit.add_argument('--max-pairs', type=int)
    limit.add_argument('--all-pairs', action='store_true', help='Обработать весь комплект R1/R2 до конца файлов')
    p.add_argument('--mismatches', type=int, default=2,
                   help='Общий бюджет замен и разрывов на прочтение (от 0 до 5, по умолчанию 2)')
    p.add_argument('--indels', type=int, default=0, metavar='{0,1}',
                   help='1 разрешает одну внутреннюю вставку или делецию длиной 1 основание, 0 допускает только замены')
    p.add_argument('--processes', type=int, choices=(1, 2), default=1)
    p.add_argument('--seqmap-memory-mb', type=int, default=512); p.add_argument('--sort-memory-mb', type=int, default=128)
    p.add_argument('--timeout', type=int, help='Секунды на этап (900 при --indels 0, 14400 при --indels 1)')
    p.add_argument('--native-only',action='store_true',help='Сохранить проверяемый компактный ELAND2 для отдельного этапа finish')
    p.add_argument('--mapq-model', help='Модель для выбранного режима: grch38-pe148, grch38-pe148-indel1 или путь к JSON')
    p.add_argument('--version', action='version', version=VERSION)
    a = p.parse_args(argv)
    if a.timeout is None and not a.all_pairs:
        a.timeout=14400 if a.indels==1 else 900
    if sys.platform.startswith('linux'):
        def interrupted(signum, frame): raise KeyboardInterrupt()
        signal.signal(signal.SIGTERM, interrupted)
    try:
        require(not (a.native_only and a.mapq_model),'Для двухэтапного запуска примените модель после finish')
        if a.mapq_model is None:
            return run(a)
        from .seqmap_mapq import apply_model,load_model
        _,protocol=load_model(a.mapq_model)
        require(a.mismatches==protocol['mismatches'] and a.indels==protocol['indels'],
                'Параметры SeqMap не соответствуют модели')
        require(digest(a.reference)==protocol['reference_sha256'] and
                digest(shutil.which(a.seqmap) or a.seqmap)==protocol['seqmap_sha256'],
                'Референс или программа SeqMap не соответствует модели')
        run(a, emit_completion=False)
        output=Path(a.output_dir).resolve()
        result=apply_model(output,a.mapq_model,output/'calibrated',a.samtools)
        print(json.dumps(dict(output_dir=str(output),calibrated_bam=str(output/'calibrated/alignments.bam'),
                              status='succeeded',mapped_ge20=result['verified']['mapped_ge20'])))
        return 0
    except KeyboardInterrupt: print('Прервано; дочерние процессы остановлены.', file=sys.stderr); return 130
    except (HistoryError, OSError, UnicodeError, ValueError, KeyError, TypeError, subprocess.SubprocessError) as e:
        print('Ошибка SeqMap → BAM: '+str(e), file=sys.stderr); return 2


if __name__ == '__main__':
    sys.exit(main())
