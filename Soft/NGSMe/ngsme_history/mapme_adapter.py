"""Read the native receipts for MapMe's short-PE alignment and mapping qualities."""
from pathlib import Path

from .io import atomic, read_json
from .validation import require

INDEX = 'index/mapme'
MANIFEST = 'mapme-inputs.tsv'
OUTPUT = 'mapme-output'
BAM = OUTPUT + '/alignments/000001.bam'
SUMMARY = OUTPUT + '/summary.json'
RUN = OUTPUT + '/run.json'
VERSION = '0.2.10'
MODEL_SHA256 = 'c76d69bc8b63e0c9856f6262ce55b305a14bb2939ee82272ad5bb9effdd86137'
WARNING = ('MapMe 0.2.10 оценивает MAPQ каждого конца пары встроенной моделью на CPU. '
           'Неоднозначные размещения и прочтения вне области модели могут получить MAPQ 0. '
           'Даже корректные выравнивания могут иметь MAPQ ниже 30.')


def check_plan_version(tools):
    banner = tools.get('mapme', {}).get('version')
    require(isinstance(banner, str) and banner.strip() == 'mapme ' + VERSION,
            f'План картирования требует другой версии MapMe ({banner}). Создайте новый план для MapMe {VERSION}.')


def write_manifest(work, r1, r2, sample_id, library_id, read_group_id):
    fields = (str(read_group_id), str(sample_id), str(library_id), str(read_group_id), str(r1), str(r2))
    require(all(value.strip() and not any(c in value for c in '\t\n\r\0') for value in fields),
            'MapMe: пустое поле или управляющий символ в манифесте FASTQ')
    require(all(all(32 <= ord(c) <= 126 for c in value) for value in fields[1:4]),
            'MapMe: имя образца, библиотеки и группы прочтений в BAM должны состоять из печатных ASCII-символов')
    target = Path(work) / MANIFEST
    header = 'input_set_id\tsample_id\tlibrary_id\tread_group_id\tr1\tr2\n'
    atomic(target, (header + '\t'.join(fields) + '\n').encode('utf-8'))
    return target


def mapping_quality(summary, pairs, mapped):
    config = summary.get('config', {})
    require(isinstance(config, dict), 'MapMe: неверная конфигурация в отчёте')
    version = config.get('mapme_version')
    stats = summary.get('mapq')
    if type(stats) is int and stats == 0 and version in (None, '0.2.9'):
        # Older NGSMe runs store the native 0.2.9 scalar even after BAM cleanup.
        return dict(version='0.2.9', mapq=0, mapq_policy='zero', mapped_mapq0=mapped, mapped_ge20=0, mapped_ge30=0)
    require(version == VERSION and isinstance(stats, dict), 'MapMe: неизвестная версия или структура отчёта MAPQ')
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
    require(row.get('status') == row.get('bam_status') == 'completed' and row.get('input_fully_read') is True
            and row.get('bam') == 'alignments/000001.bam',
            'MapMe: отсутствует завершённый BAM для выбранной пары')
    count = row.get('pairs_read')
    require(type(count) is int and count >= 0 and (expected_reads is None or 2 * count == expected_reads),
            'MapMe: число обработанных пар расходится с входными FASTQ')
    mapped = row.get('counters', {}).get('mapped_reads')
    require(type(mapped) is int and 0 <= mapped <= 2 * count, 'MapMe: некорректное число картированных прочтений')
    return dict(pairs_read=count, mapped_reads=mapped, gpu_used=summary.get('gpu_used'),
                accelerator=summary.get('acceleration', {}).get('resolved'), summary=SUMMARY,
                **mapping_quality(summary, count, mapped))


def verify_output(work, expected_reads=None):
    result = read_summary(work, expected_reads)
    require(result['version'] == VERSION and result['mapq_policy'] == 'calibrated'
            and result.get('model_sha256') == MODEL_SHA256,
            'MapMe: ожидается встроенная калиброванная модель версии ' + VERSION)
    require((Path(work)/BAM).is_file(), 'MapMe: отсутствует нативный BAM для выбранной пары')
    return result
