"""Normalisation and interval-aware arithmetic, independent of the CLI."""
from __future__ import annotations

import math
import re


MODULES = {
    "basic": "Basic Statistics", "quality": "Per base sequence quality",
    "adapter": "Adapter Content", "n_content": "Per base N content",
    "length": "Sequence Length Distribution", "overrepresented": "Overrepresented sequences",
    "base_content": "Per base sequence content", "gc": "Per sequence GC content",
    "duplication": "Sequence Duplication Levels", "tile": "Per tile sequence quality",
    "sequence_quality": "Per sequence quality scores", "kmer": "Kmer Content",
}
CORE = ("basic", "quality", "adapter", "n_content", "length")


def number(value, low=0, high=None):
    result = float(value)
    if not math.isfinite(result) or result < low or (high is not None and result > high):
        raise ValueError(f"Недопустимое числовое значение: {value}")
    return result


def interval(value, allow_zero=False):
    match = re.fullmatch(r"(\d+)(?:-(\d+))?", value)
    if not match:
        raise ValueError(f"Некорректный интервал: {value}")
    start, end = int(match[1]), int(match[2] or match[1])
    if start < (0 if allow_zero else 1) or end < start:
        raise ValueError(f"Некорректный интервал: {value}")
    return {"start": start, "end": end}


def _rows(module):
    return [dict(zip(module.columns, row)) for row in module.rows]


def _positions(rows):
    rows.sort(key=lambda row: (row["start"], row["end"]))
    for previous, current in zip(rows, rows[1:]):
        if current["start"] <= previous["end"]:
            raise ValueError("Перекрывающиеся или повторяющиеся интервалы")
    return rows


def continuous(rows):
    return bool(rows) and rows[0]["start"] == 1 and all(
        right["start"] == left["end"] + 1 for left, right in zip(rows, rows[1:]))


def normalise(report):
    metrics, missing = {}, []
    for key, name in MODULES.items():
        module = report.modules.get(name)
        reason = None
        if module is None:
            reason = "Модуль отсутствует"
        elif not module.complete:
            reason = "Модуль структурно неполон"
        else:
            try:
                metrics[key] = _normalise_module(key, module)
            except (ValueError, KeyError, TypeError, OverflowError) as error:
                reason = f"Недостаточные или некорректные количественные данные: {error}"
        if reason:
            metrics[key] = None
            missing.append({"module": name, "required_for_decision": key in CORE, "reason": reason})
    # Missing end-position coverage is not evidence that the unobserved tail is good.
    quality, ns, lengths = metrics["quality"], metrics["n_content"], metrics["length"]
    basic = metrics["basic"]
    if basic and not basic["filename"]:
        missing.append({"module": MODULES["basic"], "required_for_decision": True,
                        "reason": "Отсутствует идентификатор исходного файла Filename"})
    if basic and lengths and sum(r['count'] for r in lengths) != basic['total_sequences']:
        missing.append({"module": MODULES["length"], "required_for_decision": True,
                        "reason": "Количество в распределении длин противоречит Total Sequences"})
        # The original rows are available in Report.modules. Their counts must
        # not support a recommendation about tail coverage in another module.
        metrics['length'] = lengths = None
    if basic and lengths:
        # FastQC pads its length histogram beyond the observed min/max (e.g.
        # a 150-152 bin for reads ending at 151). Bounds of occupied bins are
        # not exact extrema. Basic Statistics reports the actual extrema.
        occupied = [r for r in lengths if r["count"] > 0]
        lo, hi = basic["sequence_length"]["start"], basic["sequence_length"]["end"]
        if (occupied[0]["start"] <= lo <= occupied[0]["end"] and
                occupied[-1]["start"] <= hi <= occupied[-1]["end"]):
            for row in occupied:
                start, end = max(lo, row["start"]), min(hi, row["end"])
                if (start, end) != (row["start"], row["end"]):
                    row["reported_start"], row["reported_end"] = row["start"], row["end"]
                    row["start"], row["end"] = start, end
        else:
            missing.append({"module": MODULES["length"], "required_for_decision": True,
                            "reason": "Sequence length из Basic Statistics не согласуется с занятыми интервалами распределения длин"})
            metrics['length'] = lengths = None
    expected_end = (basic["sequence_length"]["end"] if basic else
                    max((r["end"] for r in (lengths or []) if r["count"] > 0), default=None))
    for key, rows in (("quality", quality), ("n_content", ns)):
        if rows and (not continuous(rows) or (expected_end and rows[-1]["end"] != expected_end)):
            missing.append({"module": MODULES[key], "required_for_decision": True,
                            "reason": f"Позиции не покрывают непрерывно всю длину прочтения: конец таблицы {rows[-1]['end']}, ожидаемый конец {expected_end}"})
    return metrics, missing


def _normalise_module(key, module):
    raw = _rows(module)
    if key in ("overrepresented", "kmer") and not raw:
        return []  # FastQC emits a genuinely empty table when none are detected.
    if not raw and key != "duplication":
        raise ValueError("Таблица пуста")
    if key == "basic":
        data = {}
        for row in raw:
            field = row["Measure"]
            if field in data:
                raise ValueError(f"Повтор Measure: {field}")
            data[field] = row["Value"]
        total = number(data["Total Sequences"])
        if not total.is_integer():
            raise ValueError("Total Sequences не является целым")
        return {"filename": data.get("Filename"), "total_sequences": int(total),
                "sequence_length": interval(data["Sequence length"], allow_zero=True),
                "gc_percent": number(data["%GC"], high=100) if "%GC" in data else None,
                "encoding": data.get("Encoding"), "file_type": data.get("File type"),
                "filtered_sequences": number(data['Sequences flagged as poor quality']) if 'Sequences flagged as poor quality' in data else None}
    if key == "quality":
        result = []
        fields = {"mean": "Mean", "median": "Median", "q1": "Lower Quartile",
                  "q3": "Upper Quartile", "p10": "10th Percentile", "p90": "90th Percentile"}
        for row in raw:
            item = interval(row["Base"])
            for field, column in fields.items():
                item[field] = number(row[column], low=-10, high=93) if column in row else None
            if item["mean"] is None or item["median"] is None:
                raise ValueError("Отсутствуют Mean или Median")
            ordered = [item[f] for f in ("p10", "q1", "median", "q3", "p90") if item[f] is not None]
            if ordered != sorted(ordered):
                raise ValueError("Нарушен порядок перцентилей/квартилей")
            result.append(item)
        return _positions(result)
    if key == "adapter":
        if len(module.columns) < 2 or module.columns[0] not in ("Position", "Base"):
            raise ValueError("Не найдены столбцы адаптеров")
        if len(set(module.columns)) != len(module.columns):
            raise ValueError("Повторяющиеся столбцы адаптеров")
        result = _positions([dict(interval(row[module.columns[0]]),
                                  values={c: number(row[c], high=100) for c in module.columns[1:]}) for row in raw])
        for left, right in zip(result, result[1:]):
            if any(right["values"][c] + 1e-6 < left["values"][c] for c in module.columns[1:]):
                raise ValueError("Adapter Content не является кумулятивным")
        return result
    if key == "n_content":
        return _positions([dict(interval(row["Base"]), percent=number(row["N-Count"], high=100)) for row in raw])
    if key == "length":
        result = _positions([dict(interval(row["Length"], allow_zero=True), count=number(row["Count"])) for row in raw])
        if any(not row['count'].is_integer() for row in result):
            raise ValueError('Число прочтений в интервале длины должно быть целым')
        if sum(r["count"] for r in result) <= 0:
            raise ValueError("В распределении длин нет прочтений")
        return result
    if key == "overrepresented":
        return [{"sequence": row["Sequence"], "count": number(row["Count"]),
                 "percent": number(row["Percentage"], high=100), "possible_source": row["Possible Source"]} for row in raw]
    if key == "base_content":
        result = _positions([dict(interval(row["Base"]), **{c: number(row[c], high=100) for c in "GATC"}) for row in raw])
        if any(sum(r[c] for c in "GATC") > 100.01 for r in result):
            raise ValueError("Сумма A/T/G/C превышает 100%")
        return result
    if key == "gc":
        result = [{"gc_percent": number(row["GC Content"], high=100), "count": number(row["Count"])} for row in raw]
        if math.fsum(r["count"] for r in result) <= 0:
            raise ValueError("Пустое распределение GC")
        if len({r["gc_percent"] for r in result}) != len(result):
            raise ValueError("Повторяющиеся интервалы GC")
        return sorted(result, key=lambda r: r["gc_percent"])
    if key == "duplication":
        annotations = module.annotations
        if "Total Deduplicated Percentage" in annotations:
            fraction = 100 - number(annotations["Total Deduplicated Percentage"], high=100)
            method = "100 - Total Deduplicated Percentage"
        elif "Total Duplicate Percentage" in annotations:
            fraction = number(annotations["Total Duplicate Percentage"], high=100)
            method = "Total Duplicate Percentage (legacy FastQC)"
        else:
            raise ValueError("Нет итогового процента дупликации; Relative count не заменяет его")
        return {"estimated_duplicate_percent": fraction, "method": method, "distribution": raw}
    if key == "tile":
        result = [dict(interval(row["Base"]), tile=row["Tile"], deviation_q=number(row["Mean"], low=-93, high=93)) for row in raw]
        return sorted(result, key=lambda r: (r["tile"], r["start"]))
    if key == 'sequence_quality':
        rows = [{'quality': number(r['Quality'], low=-10, high=93), 'count': number(r['Count'])} for r in raw]
        if sum(r['count'] for r in rows) <= 0 or len({r['quality'] for r in rows}) != len(rows):
            raise ValueError('Пустое/неоднозначное распределение среднего качества')
        return sorted(rows, key=lambda r: r['quality'])
    if key == 'kmer':
        result = []
        for r in raw:
            ratio = r.get('Obs/Exp Max', r.get('Obs/Exp Overall'))
            if ratio is None:
                raise ValueError('Неизвестные столбцы Kmer Content')
            result.append({'sequence': r['Sequence'], 'count': number(r['Count']),
                           'maximum_enrichment': number(ratio), 'max_position': r.get('Max Obs/Exp Position'),
                           'raw': r})
        return result
    raise ValueError(f"Неизвестный модуль: {key}")


def segments(rows, predicate):
    """Contiguous bin runs; a single wide bin never counts as several bins."""
    result, run = [], []
    for row in rows:
        if predicate(row):
            if run and row["start"] != run[-1]["end"] + 1:
                result.append(run)
                run = []
            run.append(row)
        elif run:
            result.append(run)
            run = []
    if run:
        result.append(run)
    return result


def span(rows):
    return sum(r["end"] - r["start"] + 1 for r in rows)


def sustained(rows, total_bases, settings):
    return span(rows) >= max(settings['min_bases'], math.ceil(settings['min_fraction'] * total_bases))


def coverage_bounds(lengths, position):
    if not lengths:
        return None
    total = sum(r["count"] for r in lengths)
    lower = sum(r["count"] for r in lengths if r["start"] >= position)
    upper = sum(r["count"] for r in lengths if r["end"] >= position)
    return {"lower_percent": 100 * lower / total, "upper_percent": 100 * upper / total,
            "lower_reads": lower, "upper_reads": upper, "total_reads": total}
