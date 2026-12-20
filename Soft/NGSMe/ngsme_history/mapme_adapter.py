"""Read the native receipts for MapMe's short-PE alignment and mapping qualities."""
import gzip
import hashlib
import re
import tempfile
from pathlib import Path
from time import monotonic

from .io import atomic, digest, encoded, read_json
from .validation import HistoryError, loads, require

INDEX = 'index/mapme'
MANIFEST = 'mapme-inputs.tsv'
OUTPUT = 'mapme-output'
BAM = OUTPUT + '/alignments/000001.bam'
SUMMARY = OUTPUT + '/summary.json'
RUN = OUTPUT + '/run.json'
EVENTS = OUTPUT + '/events.jsonl'
VERSION = '0.2.20'
# Receipt compatibility is independent of which binary may execute a new plan.
GROUP_REPORT_VERSIONS = ('0.2.15', '0.2.16', '0.2.17', '0.2.18', '0.2.19', VERSION)
V2_REPORT_VERSIONS = ('0.2.12', '0.2.13', '0.2.14') + GROUP_REPORT_VERSIONS
HISTOGRAM_REPORT_VERSIONS = ('0.2.10', '0.2.11') + V2_REPORT_VERSIONS
MODEL_ID = 'mapme-0.2.12-grch38p14-truth-v2'
MODEL_SHA256 = '6e7921e8646aa16c52fc8694e6b85724757656fbe7f88d48d0b0a311adaac6b0'
REFERENCE_SHA256 = 'df6e4918316e05a9cc1fd29c352841d3678b607d7a436819cd43371b52c814c0'
REFERENCE_BYTES = 3339739109
WARNING = (f'MapMe {VERSION} оценивает MAPQ каждого конца пары на CPU с моделью для '
           'исходного GCF_000001405.40_GRCh38.p14_genomic.fna. Неоднозначные размещения '
           'и прочтения вне области модели могут получить MAPQ 0.')


class IndexEvents:
    """Follow complete native event lines without making diagnostics a completion marker."""
    def __init__(self, work, lanes, emit):
        self.path = Path(work)/EVENTS
        self.lanes = list(lanes)
        self.emit = emit
        self.offset = self.next_poll = 0

    def poll(self, final=False):
        if not final and monotonic() < self.next_poll:
            return
        self.next_poll = monotonic() + 1
        for line in self._new_lines():
            try:
                event = loads(line)
            except HistoryError:
                continue
            if isinstance(event, dict) and event.get('tool') == 'mapme':
                self._index_event(event)

    def _new_lines(self):
        try:
            with self.path.open('rb') as stream:
                stream.seek(self.offset)
                for line in stream:
                    if not line.endswith(b'\n'):
                        break  # The mapper can still be writing this record.
                    self.offset += len(line)
                    yield line
        except OSError:
            return  # The file may not yet exist, especially during Conda startup.

    def _index_event(self, event):
        payload = event.get('payload')
        if not isinstance(payload, dict):
            return
        kind = event.get('stage'), event.get('event_type')
        modes = ('resident', 'paged')
        if kind == ('index_and_reference', 'stage_finished') and payload.get('index_access') in modes:
            data = dict(index_access=payload['index_access'])
            if payload.get('index_access_requested') in ('auto', *modes):
                data['requested'] = payload['index_access_requested']
        elif kind == ('map', 'index_access_changed') and payload.get('from') in modes and payload.get('to') in modes:
            data = dict(index_access=payload['to'], previous=payload['from'])
            if event.get('input_set_id') in self.lanes:
                data['job'] = event['input_set_id']
            if isinstance(payload.get('reason'), str) and re.fullmatch('[a-z0-9_]{1,80}', payload['reason']):
                data['reason'] = payload['reason']
            if type(payload.get('elapsed_ms')) is int and payload['elapsed_ms'] >= 0:
                data['elapsed_ms'] = payload['elapsed_ms']
        else:
            return
        self.emit(dict(data, lanes=self.lanes))


def index_message(data):
    mode = data['index_access']
    previous = data.get('previous', data.get('requested'))
    change = f'{previous} → {mode}' if previous and previous != mode else mode
    text = 'индекс в памяти' if mode == 'resident' else 'постраничное чтение индекса, возможно замедление'
    if data.get('previous') == mode == 'paged':
        text = 'уменьшен кеш страниц индекса, возможно замедление'
    details = [f"с начала запуска {data['elapsed_ms']} мс"] if 'elapsed_ms' in data else []
    if data.get('reason'):
        reasons = {'hard_limit_reduced': 'уменьшился лимит памяти',
                   'external_ram_headroom': 'мало свободной памяти',
                   'cgroup_memory_headroom': 'мало свободной памяти в cgroup',
                   'resident_budget_recovered': 'снова достаточно памяти'}
        details.append(reasons.get(data['reason'], data['reason']))
    return ' · '.join([f'MapMe · {change} · {text}', *details])


def check_reference_sha256(sha):
    require(sha == REFERENCE_SHA256,
            f'Модель MAPQ MapMe {VERSION} требует GCF_000001405.40_GRCh38.p14_genomic.fna '
            f'с SHA-256 {REFERENCE_SHA256}; получено {sha}. Выберите исходную FASTA '
            'со всеми заголовками и переносами строк или другой картировщик.')


def snapshot_reference(source, destination):
    """Copy the exact uncompressed FASTA, preserving the v2 model's byte identity."""
    source, destination = Path(source), Path(destination)
    before = source.stat()
    compressed = source.suffix.lower() == '.gz'
    if not compressed:
        require(before.st_size == REFERENCE_BYTES,
                f'Mодель MAPQ MapMe {VERSION} требует исходную FASTA GCF_000001405.40_GRCh38.p14_genomic.fna '
                f'размером {REFERENCE_BYTES} байт (SHA-256 {REFERENCE_SHA256}); '
                f'размер выбранной FASTA {before.st_size} байт. Выберите нужный референс или другой картировщик.')
    opener = gzip.open if compressed else open
    checksum = hashlib.sha256()
    with tempfile.NamedTemporaryFile(dir=destination.parent, delete=False) as out:
        pending = Path(out.name)
    try:
        with opener(source, 'rb') as inp, pending.open('wb') as out:
            for block in iter(lambda: inp.read(1 << 20), b''):
                require(out.tell() + len(block) <= REFERENCE_BYTES,
                        f'Размер распакованной FASTA превышает размер референса модели MapMe {VERSION}.')
                checksum.update(block)
                out.write(block)
        sha = checksum.hexdigest()
        check_reference_sha256(sha)
        source_sha = digest(source) if compressed else sha
        after = source.stat()
        require((before.st_size, before.st_mtime_ns) == (after.st_size, after.st_mtime_ns),
                'Референс изменился во время подготовки: ' + str(source))
        # The hash above authenticates the entire reference including its alphabet and syntax.
        # Use SAM sequence names while leaving the descriptive FASTA headers intact on disk.
        sizes = {}
        with pending.open('rb') as inp:
            for line in inp:
                if line.startswith(b'>'):
                    name = line[1:].split(None, 1)[0].decode('ascii')
                    sizes[name] = 0
                else:
                    sizes[name] += len(line.rstrip(b'\r\n'))
        pending.replace(destination)
    finally:
        pending.unlink(missing_ok=True)
    return (dict(sequences=sizes, total_bases=sum(sizes.values()), normalized_sha256=sha,
                 snapshot_policy='exact uncompressed bytes'),
            dict(path=str(source), sha256=source_sha, size_bytes=before.st_size))


def check_plan_version(tools):
    mapper = tools.get('mapme') if isinstance(tools, dict) else None
    banner = mapper.get('version') if isinstance(mapper, dict) else None
    require(banner == 'mapme ' + VERSION,
            f'План картирования требует другой версии MapMe ({banner}). Создайте новый план для MapMe {VERSION}.')


def manifest_row(r1, r2, sample_id, library_id, read_group_id):
    fields = (str(read_group_id), str(sample_id), str(library_id), str(read_group_id), str(r1), str(r2))
    require(all(value.strip() and not any(c in value for c in '\t\n\r\0') for value in fields),
            'MapMe: пустое поле или управляющий символ в манифесте FASTQ')
    require(all(all(32 <= ord(c) <= 126 for c in value) for value in fields[1:4]),
            'MapMe: имя образца, библиотеки и группы прочтений в BAM должны состоять из печатных ASCII-символов')
    return '\t'.join(fields) + '\n'


def write_manifest(work, r1, r2, sample_id, library_id, read_group_id):
    return write_rows(work, [manifest_row(r1, r2, sample_id, library_id, read_group_id)])


def write_rows(work, rows):
    target = Path(work) / MANIFEST
    header = 'input_set_id\tsample_id\tlibrary_id\tread_group_id\tr1\tr2\n'
    atomic(target, (header + ''.join(rows)).encode('utf-8'))
    return target


def mapping_quality(summary, pairs, mapped):
    config = summary.get('config', {})
    require(isinstance(config, dict), 'MapMe: неверная конфигурация в отчёте')
    version = config.get('mapme_version')
    stats = summary.get('mapq')
    if type(stats) is int and stats == 0 and version in (None, '0.2.9'):
        # Older NGSMe runs store the native 0.2.9 scalar even after BAM cleanup.
        return dict(version='0.2.9', mapq=0, mapq_policy='zero', mapped_mapq0=mapped, mapped_ge20=0, mapped_ge30=0)
    require(version in HISTOGRAM_REPORT_VERSIONS and isinstance(stats, dict),
            'MapMe: неизвестная версия или структура отчёта MAPQ')
    policy = stats.get('policy')
    require(policy in ('zero', 'calibrated') and summary.get('mapq_policy') == policy
            and summary.get('mapq_calibrated') is (policy == 'calibrated'), 'MapMe: несогласованный режим MAPQ')
    hist = stats.get('histogram')
    unmapped = 2 * pairs - mapped
    # The native histogram includes every BAM record; unmapped ends always have Q0.
    require(isinstance(hist, list) and len(hist) == 41 and all(type(n) is int and n >= 0 for n in hist)
            and sum(hist) == 2 * pairs and hist[0] >= unmapped
            and type(stats.get('mapped')) is int and stats['mapped'] == mapped
            and type(stats.get('unmapped')) is int and stats['unmapped'] == unmapped,
            'MapMe: гистограмма MAPQ расходится с числом картированных и некартированных концов')
    metrics = dict(version=version, mapq_policy=policy, mapped_mapq0=hist[0]-unmapped,
                   mapped_ge20=sum(hist[20:]), mapped_ge30=sum(hist[30:]))
    if policy == 'calibrated':
        model = stats.get('model_id')
        sha = stats.get('model_sha256')
        require(isinstance(model, str) and model and isinstance(sha, str) and len(sha) == 64
                and all(c in '0123456789abcdef' for c in sha), 'MapMe: отсутствует идентификатор или SHA-256 модели MAPQ')
        metrics.update(model_id=model, model_sha256=sha)
        if version in V2_REPORT_VERSIONS:
            binding = stats.get('reference_binding')
            # MapMe can also report an explicitly unbound external v1 model.
            # Such a receipt remains readable, but cannot pass verify_output.
            if model != MODEL_ID and binding == {'kind':'unbound_legacy'}:
                return metrics
            identity = stats.get('reference_identity')
            require(isinstance(binding, dict) and binding.get('kind') == 'exact_fasta_sha256'
                    and isinstance(identity, dict) and identity.get('sha256') == binding.get('sha256')
                    and isinstance(identity.get('sha256'), str) and re.fullmatch(r'[0-9a-f]{64}', identity['sha256']),
                    'MapMe: референс не соответствует модели в отчёте MAPQ')
            metrics['reference_sha256'] = identity['sha256']
    else:
        require(hist[0] == 2 * pairs, 'MapMe: обнаружен положительный MAPQ при режиме zero')
        metrics['mapq'] = 0
    return metrics


def read_summary(work, expected_reads=None):
    """Verify the two native JSON reports, even after intermediate BAM cleanup."""
    work = Path(work)
    state, summary = read_json(work / RUN), read_json(work / SUMMARY)
    require(state.get('status') == summary.get('status') == 'completed'
            and state.get('run_id') and state['run_id'] == summary.get('run_id'),
            'MapMe: маркер завершения и итоговый отчёт не согласованы')
    rows = summary.get('input_sets')
    require(summary.get('input_fully_read') is True and isinstance(rows, list) and len(rows) == 1,
            'MapMe: в отчёте не подтверждено полное чтение одной пары FASTQ')
    row = rows[0]
    ordinal = 1
    if 'group_source' in summary or 'group_source' in state:
        source = summary.get('group_source')
        require(isinstance(source, dict) and state.get('group_source') == source
                and type(source.get('ordinal')) is int and 1 <= source['ordinal'] <= 32
                and source.get('lane') == row.get('input_set_id') == row.get('read_group_id')
                and summary.get('config', {}).get('mapme_version') in GROUP_REPORT_VERSIONS
                and all(summary['mapq'].get(k) == v for k, v in row['mapq'].items())
                and source.get('row_sha256') == hashlib.sha256(encoded(row)).hexdigest(),
                'MapMe: нарушена привязка дорожки к групповому отчёту')
        ordinal = source['ordinal']
    require(row.get('status') == row.get('bam_status') == 'completed' and row.get('input_fully_read') is True
            and row.get('bam') == f'alignments/{ordinal:06}.bam',
            'MapMe: отсутствует завершённый BAM для выбранной пары')
    count = row.get('pairs_read')
    require(type(count) is int and count >= 0 and (expected_reads is None or 2 * count == expected_reads),
            'MapMe: число обработанных пар расходится с входными FASTQ')
    mapped = row.get('counters', {}).get('mapped_reads')
    require(type(mapped) is int and 0 <= mapped <= 2 * count, 'MapMe: некорректное число картированных прочтений')
    return dict(pairs_read=count, mapped_reads=mapped, gpu_used=summary.get('gpu_used'),
                accelerator=summary.get('acceleration', {}).get('resolved'), summary=SUMMARY,
                **mapping_quality(summary, count, mapped))


def check_calibration(result):
    require(result['version'] == VERSION and result['mapq_policy'] == 'calibrated'
            and result.get('model_id') == MODEL_ID and result.get('model_sha256') == MODEL_SHA256
            and result.get('reference_sha256') == REFERENCE_SHA256,
            f'Ожидается MapMe {VERSION} и встроенная модель {MODEL_ID} для исходного референса.')


def verify_output(work, expected_reads=None):
    result = read_summary(work, expected_reads)
    check_calibration(result)
    require('group_source' not in read_json(Path(work)/SUMMARY), 'MapMe: ожидается отдельный нативный отчёт')
    require((Path(work)/BAM).is_file(), 'MapMe: отсутствует нативный BAM для выбранной пары')
    return result
