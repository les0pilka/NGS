"""Whole-file SeqMap inputs and strict native TSV validation; no read splitting.

SeqMap itself is unchanged. All workers read the same complete FASTA snapshot.
This module is called by the Bash orchestrator; it never evaluates shell text.
"""
from functools import lru_cache
import gzip
import hashlib
from pathlib import Path
import re
import sqlite3

from .io import atomic, digest, encoded, read_json
from .validation import HistoryError, require

HEADER = 'trans_id\ttrans_coord\ttarget_seq\tprobe_id\tprobe_seq\tnum_mismatch\tstrand'
DNA = set('ACGTNRYKMSWBDHV')
MIB = 1024 * 1024
VALIDATION_POLICY = 'seqmap-1.0.13-native-boundary-v1'
PROBE_PATTERN = re.compile(r'probe[1-9][0-9]*')
DNA_PATTERN = re.compile(r'[ACGTNRYKMSWBDHV]+')


def native_boundary_match(target, sequence, distance, strand, position, reference_length, indels):
    """SeqMap _mismatch2 counts a missing reference suffix as mismatches.

    With duplicated reverse probes (the default adapter), the native window can
    end at the contig boundary. Output on '-' is reverse-complemented, so the
    omitted suffix appears at the beginning of the original probe orientation.
    This is not an enabled internal indel. Accept only this proven native case.
    """
    missing=len(sequence)-len(target)
    if not (indels==0 and 0<missing<=distance and position+len(target)-1==reference_length):return False
    aligned=sequence[:len(target)] if strand=='+' else sequence[missing:]
    return missing+sum(a!=b for a,b in zip(target,aligned))==distance


def memory_available_bytes():
    """Read Linux's estimate, respecting finite cgroup v2 ancestor limits too."""
    values = dict(line.split(':',1) for line in Path('/proc/meminfo').read_text().splitlines())
    available = int(values['MemAvailable'].split()[0]) * 1024
    evidence = {'mem_available_bytes': available, 'cgroup_limits': []}
    for line in Path('/proc/self/cgroup').read_text().splitlines():
        if not line.startswith('0::'): continue
        relative = Path(line[3:].lstrip('/'))
        require('..' not in relative.parts, 'Не удалось безопасно определить cgroup памяти')
        root = Path('/sys/fs/cgroup'); current = root / relative
        while current == root or root in current.parents:
            try:
                maximum = (current/'memory.max').read_text().strip()
                used = int((current/'memory.current').read_text())
                if maximum != 'max':
                    remaining = max(0,int(maximum)-used)
                    evidence['cgroup_limits'].append({'path':str(current),'limit_bytes':int(maximum),'used_bytes':used})
                    available = min(available,remaining)
            except FileNotFoundError: pass
            if current == root:break
            current = current.parent
    evidence['effective_available_bytes'] = available
    return available,evidence


def memory_budget(workers, requested=None):
    available,evidence = memory_available_bytes()
    reserve = max(1024*MIB,available//4)
    share = max(0,available-reserve)//workers//MIB
    require(share >= 64, 'Недостаточно доступной RAM для SeqMap с резервом; уменьшите число процессов')
    require(requested is None or (type(requested) is int and 64 <= requested <= share),
            f'Бюджет SeqMap превышает доступную долю RAM: максимум {share} МиБ на процесс')
    return {'policy':'Linux available RAM minus max(1 GiB,25%), divided among workers',
            'source':evidence,'workers':workers,'reserved_bytes':reserve,
            'requested_per_process_mib':requested,'per_process_mib':share if requested is None else requested,
            'hard_limit':False,
            'meaning':'SeqMap /available_memory estimate; disables allocation-based detection, not an OS memory limit'}


def log_tail(path):
    try:
        with path.open('rb') as stream:
            end = stream.seek(0, 2)
            stream.seek(max(0, end - 32768))
            return stream.read(32768).decode('utf-8', errors='replace')
    except OSError:
        return ''


def memory_refusal(stdout, stderr):
    text = log_tail(stdout) + '\n' + log_tail(stderr)
    if 'not enough memory' not in text.lower():
        return ''
    available = re.findall(r'available memory:\s*(\d+)MB', text, re.I)
    needed = re.findall(r'estimated memory usage:\s*(\d+)MB', text, re.I)
    if available and needed:
        return f'лимит {available[-1]} МиБ, оценка SeqMap {needed[-1]} МиБ'
    return 'SeqMap сообщил о нехватке памяти'


def worker_failure(directory, job):
    detail = memory_refusal(directory/job['stdout'], directory/job['stderr'])
    if detail:
        return f"SeqMap: заданию {job['index']+1} недостаточно памяти ({detail}). Журнал: {job['stdout']}"
    return f"SeqMap: задание {job['index']+1} завершилось с кодом {job['exit_code']}. Журналы: {job['stdout']}, {job['stderr']}"


def snapshot_reference(source, target):
    """Preserve every uncompressed FASTA byte, including full native SeqMap tags."""
    opener = gzip.open if str(source).lower().endswith('.gz') else open
    sizes = {}; ids = set(); current = None; total = 0
    with opener(source, 'rb') as inp, Path(target).open('wb') as out:
        for raw in inp:
            require(b'\r' not in raw, 'SeqMap: референс должен иметь Linux-переносы LF; CRLF нельзя менять незаметно')
            line = raw.removesuffix(b'\n').decode('ascii')
            if line.startswith('>'):
                require(current is None or sizes[current] > 0, 'Пустая последовательность FASTA')
                current = line[1:]
                require(current.strip() and all(ord(c) >= 32 and ord(c) != 127 for c in current),
                        'SeqMap: заголовок FASTA содержит управляющий символ или TAB')
                identifier = current.split()[0]
                require(current not in sizes and identifier not in ids, 'Повторный ID FASTA')
                ids.add(identifier); sizes[current] = 0
            elif line:
                require(current is not None and not set(line.upper())-DNA, 'Некорректная последовательность FASTA')
                sizes[current] += len(line); total += len(line)
            out.write(raw)
    require(sizes and sizes[current] > 0, 'Референс FASTA пуст')
    return {'sequences': sizes, 'total_bases': total, 'snapshot_policy': 'exact uncompressed bytes'}


def records(path):
    with Path(path).open('rb') as stream:
        number = 0
        while header := stream.readline():
            sequence, plus, quality = stream.readline(), stream.readline(), stream.readline()
            number += 1
            require(header.startswith(b'@') and plus.startswith(b'+') and
                    all(x.endswith(b'\n') for x in (header, sequence, plus, quality)),
                    f'Повреждённая запись FASTQ {number}')
            seq = sequence.rstrip(b'\r\n')
            require(seq and len(seq) == len(quality.rstrip(b'\r\n')), f'Некорректная длина FASTQ {number}')
            yield header, sequence, plus, quality


def prepare_reads(directory, settings, counts, reference, tool):
    """One FASTA of probes for one complete input FASTQ, retaining original IDs."""
    d=Path(directory);binary=Path(tool['prefix'])/'bin'/tool['command']
    versions=[read_json(p).get('version') for p in (Path(tool['prefix'])/'conda-meta').glob('seqmap-*.json')
              if read_json(p).get('name')=='seqmap']
    require(versions==['1.0.13'] and binary.is_file(),'Требуется проверенный SeqMap 1.0.13')
    database=d/'inputs/probe-index.sqlite';db=sqlite3.connect(database)
    db.execute('CREATE TABLE probes (ordinal INTEGER PRIMARY KEY, sequence TEXT NOT NULL, original_id TEXT NOT NULL, header TEXT NOT NULL)')
    number=0
    try:
        with (d/'inputs/probes.fa').open('wb') as probes,(d/'inputs/read-identifiers.jsonl').open('wb') as ids:
            for number,(header,seq,_,_) in enumerate(records(d/'inputs/R1.fastq'),1):
                sequence=seq.rstrip(b'\r\n').decode('ascii');original=header[1:].rstrip(b'\r\n').decode('ascii')
                require(original.split(),'Пустой ID FASTQ')
                probes.write(f'>probe{number}\n{sequence}\n'.encode('ascii'))
                ids.write(encoded({'ordinal':number,'probe_id':f'probe{number}','original_id':original.split()[0],'original_header':original}))
                db.execute('INSERT INTO probes VALUES (?,?,?,?)',(number,sequence.upper(),original.split()[0],original))
                if number%10000==0:db.commit()
        db.commit()
    finally:db.close()
    require(number==counts['total_reads'] and number>0,'Неверное число записей SeqMap')
    manifest={'schema_version':'2.0.0','mode':'whole_file','total_reads':number,'options':settings['options'],
              'reference':reference,'files':{name:digest(d/name) for name in
                ('inputs/R1.fastq','inputs/probes.fa','inputs/probe-index.sqlite','inputs/read-identifiers.jsonl')},
              'binary':str(binary),'binary_sha256':digest(binary)}
    atomic(d/'seqmap-input.json',encoded(manifest,True));return manifest


def validated_rows(directory, check=lambda:None, *, audit=None):
    d=Path(directory);m=read_json(d/'seqmap-input.json')
    audit={} if audit is None else audit
    audit.update(alignment_rows=0,boundary_truncated_rows=0,validation_policy=VALIDATION_POLICY)
    require(m.get('mode')=='whole_file' and m.get('schema_version')=='2.0.0','Неизвестный формат входов SeqMap')
    for name,sha in m['files'].items():
        check();require(digest(d/name)==sha,'Изменился вход SeqMap: '+name)
    require(digest(d/'inputs/reference.fa')==m['reference']['normalized_sha256'],'Изменился полный референс')
    require(digest(m['binary'])==m['binary_sha256'],'Изменился бинарник SeqMap')
    path=d/'matches.tsv';before=path.stat();output_hash=hashlib.sha256()
    db=sqlite3.connect(d/'inputs/probe-index.sqlite')
    @lru_cache(maxsize=4096)
    def probe(ordinal):
        row=db.execute('SELECT sequence,original_id,header FROM probes WHERE ordinal=?',(ordinal,)).fetchone()
        require(row is not None,'Неизвестный ID SeqMap');return row
    def valid(value,message):
        if not value:raise HistoryError(f'{path}: строка {line_number}: {message}')
    try:
        with path.open('rb') as stream:
            header=stream.readline();output_hash.update(header)
            require(header==(HEADER+'\n').encode(),'Неизвестный заголовок TSV SeqMap')
            for line_number,raw in enumerate(stream,2):
                check();output_hash.update(raw)
                valid(raw.endswith(b'\n'),'Оборванная строка TSV SeqMap')
                fields=raw[:-1].decode('ascii').split('\t');require(len(fields)==7,'Неверное число полей SeqMap')
                ref,pos,target,pid,sequence,distance,strand=fields
                valid(PROBE_PATTERN.fullmatch(pid) is not None,'Некорректный ID SeqMap')
                ordinal=int(pid[5:]);require(1<=ordinal<=m['total_reads'],'Чужой ID SeqMap')
                original_seq,original_id,header=probe(ordinal)
                valid(sequence==original_seq,'SeqMap изменил последовательность в TSV: '+pid)
                valid(pos.isdecimal() and distance.isdecimal(),'Некорректные координаты/расстояние SeqMap')
                position=int(pos);score=int(distance);sizes=m['reference']['sequences']
                valid(ref in sizes and position>=1 and position-1+len(target)<=sizes[ref],
                      'Координата SeqMap вне референса')
                valid(strand in ('+','-'),'Некорректная ориентация SeqMap')
                valid(DNA_PATTERN.fullmatch(target) is not None,'Некорректные символы target_seq')
                valid(score<=m['options']['mismatches'],'Расстояние превышает заданный предел')
                if abs(len(target)-len(sequence))>m['options']['indels']:
                    valid(native_boundary_match(target,sequence,score,strand,position,sizes[ref],m['options']['indels']),
                          f'Некорректная разница длин SeqMap: {pid}, target={len(target)}, probe={len(sequence)}, '
                          f'координата={position}, конец контига={sizes[ref]}, расстояние={score}, strand={strand}')
                    audit['boundary_truncated_rows']+=1
                audit['alignment_rows']+=1
                yield fields,original_id,header
        after=path.stat()
        require((before.st_dev,before.st_ino,before.st_size,before.st_mtime_ns,before.st_ctime_ns)==
                (after.st_dev,after.st_ino,after.st_size,after.st_mtime_ns,after.st_ctime_ns),'TSV изменился во время проверки')
        audit['matches_sha256']=output_hash.hexdigest()
    finally:db.close()


def validate_output(directory, check=lambda:None):
    d=Path(directory);audit={}
    for _ in validated_rows(d,check,audit=audit):pass
    result={'status':'verified','format':'seqmap-1.0.13-output_all_matches',**audit,'mode':'whole_file'}
    atomic(d/'seqmap-validation.json',encoded(result,True));return result
