"""Memory for the native Linux x86-64 SeqMap 1.0.13 ELAND:2 invocation."""
import math
from pathlib import Path

from .io import read_json
from .mapping_selection import read_names
from .validation import HistoryError, require


MIB = 1 << 20


def probe_memory(reads, minimum_length, maximum_length, mismatches, indels):
    """Bound SeqMap's own byte check; OS RSS also includes unmodelled allocations."""
    probes = 2 * reads  # both reference strands, including duplicate or invalid probes
    require(0 < probes < 2**31, 'Число прочтений превышает диапазон индекса SeqMap')
    require(0 <= indels <= 1 and indels <= mismatches <= 5, 'Неподдерживаемые параметры SeqMap')
    key_length = min(max(2, minimum_length), 31 - indels)
    useful = key_length - indels
    parts = mismatches + 1
    require(parts <= useful, 'Слишком короткие прочтения для выбранного числа правок SeqMap')
    bits = int(math.log(probes) / math.log(2))
    while parts < useful and 2 * (useful // parts) * (parts - mismatches) < bits:
        parts += 1
    lists = math.comb(parts, mismatches)
    copies, largest_set = lists, 1
    if indels and mismatches:
        # Each transition from a retained part to an omitted part adds two
        # shifted masks. Count the transitions over all choices of omitted parts.
        transitions = (parts - 1) * math.comb(parts - 2, mismatches - 1)
        copies += 2 * transitions
        largest_set += 2 * min(mismatches, parts - mismatches)

    # probe_match.h initialize(), match.cpp initialization of extra_memory_per_probe.
    # LP64/libstdc++: probe_info 80 B, vector 24 B, each of two top matches 12 B.
    probe_bytes = 80 + len(f'probe{reads}') + 4 * (mismatches + 1) + 24 + 2 * 12
    # index (4), key (8), fast index (4/4) per mask, plus sort scratch.
    shared = lists * 65536 * 4 * 8
    fixed = shared + probes * (probe_bytes + 13 * copies + 16 * largest_set)
    # Native code uses the *last* probe length; QC retains only its histogram.
    lower = fixed + probes * minimum_length
    upper = fixed + probes * maximum_length
    return dict(reads=reads, minimum_length=minimum_length, maximum_length=maximum_length,
                key_length=key_length, lists=lists, copies=copies,
                native_bytes_min=lower, native_bytes_max=upper)


def selected_estimate(qc_root, selected, options):
    jobs = {}
    for job, item in selected.items():
        branch = 'main' if item['trimmed'] else 'baseline'
        path = qc_root / job / branch / 'counts.json'
        files = read_names(item['roles'])
        try:
            counts = read_json(path)
        except OSError as exc:
            raise HistoryError(f'{files}: не удалось прочитать статистику QC ({exc.strerror}).') from exc
        require(counts['dataset_id'] == item['dataset_id'] and counts.get('pairs_verified') is True,
                f'{files}: статистика QC не соответствует выбранной паре')
        jobs[job] = {}
        for role in ('R1', 'R2'):
            data = counts['files'][role]
            require(Path(data['path']).resolve() == Path(item['roles'][role]).resolve(),
                    f'{role} {Path(item["roles"][role]).name}: файл статистики относится к другим прочтениям')
            lengths = data['lengths']
            require(type(data['reads']) is int and data['reads'] > 0 and isinstance(lengths, dict)
                    and all(k.isdecimal() and int(k) > 0 and type(v) is int and v > 0 for k, v in lengths.items())
                    and sum(lengths.values()) == data['reads'], f'{role} {Path(item["roles"][role]).name}: некорректная статистика длин FASTQ')
            sizes = [int(value) for value in lengths]
            jobs[job][role] = probe_memory(data['reads'], min(sizes), max(sizes),
                                           options['mismatches'], options['indels'])
        require(jobs[job]['R1']['reads'] == jobs[job]['R2']['reads'], f'{files}: разное число R1 и R2')
    roles = [entry for job in jobs.values() for entry in job.values()]
    minimum = math.ceil(max(r['native_bytes_min'] for r in roles) / MIB)
    upper = max(r['native_bytes_max'] for r in roles)
    # 20% planning margin, rounded up to a 64-MiB step. This is not an RSS ceiling.
    planned = max(512, math.ceil(upper * 6 / (5 * 64 * MIB)) * 64)
    return dict(model='seqmap-1.0.13-linux-x86_64-eland2', jobs=jobs,
                minimum_mb=minimum, recommended_mb=planned)
