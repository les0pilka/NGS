"""Deterministic expert rules. No CLI, filesystem output or external processes."""
from __future__ import annotations

import hashlib
import json
import math
import re

from . import SCHEMA_VERSION, __version__
from .config import load_config, validate_metadata
from .errors import ArgumentError
from .metrics import CORE, MODULES, coverage_bounds, normalise, segments, span, sustained
from .parser import Report, parse_report

DECISIONS = {
    "RECOMMENDED": "Рекомендуется предварительная обработка по выявленным показаниям.",
    "CONSIDER": "Стоит рассмотреть предварительную обработку с учётом эксперимента.",
    "NOT_INDICATED": "По доступным показателям существенных показаний к триммированию не выявлено.",
    "INSUFFICIENT_DATA": "Недостаточно данных для полного заключения; частные находки приведены ниже.",
}
GENERAL_LIMITS = [
    "Пороги являются предварительными эвристиками, а не универсальными нормативами.",
    "Агрегированные данные FastQC не задают точные позиции обрезки и потери прочтений/пар.",
    "NOT_INDICATED не доказывает ненужность триммирования и не гарантирует отсутствие загрязнения.",
]


def _context(metadata):
    warnings = []
    platform = metadata.get("platform", "")
    study = re.sub(r"[^a-z0-9]", "", metadata.get("study_type", "").lower())
    library = re.sub(r"[^a-z0-9]", "", metadata.get("library_type", "").lower())
    supported = not platform or "illumina" in platform.lower()
    if not platform:
        warnings.append("Платформа не указана: применены эвристики для коротких Illumina-прочтений.")
    elif not supported:
        warnings.append("Указанная платформа вне проверенной области правил; автоматические рекомендации триммирования отключены.")
    specialised = any(word in study + library for word in ("smallrna", "mirna", "amplicon", "targeted"))
    rna = "rna" in study + library
    if specialised:
        warnings.append("Для small RNA/ампликонных/таргетных библиотек действия требуют проверки протокола; сила рекомендаций ограничена CONSIDER.")
    elif rna:
        warnings.append("RNA-seq: дупликация, состав оснований и короткие фрагменты могут отражать биологию библиотеки.")
    if study and study not in {"wgs", "wes", "rnaseq", "rna", "targeted", "amplicon", "smallrna", "mirna", "chipseq"}:
        supported = False
        warnings.append("Тип исследования не поддержан отдельным профилем; требуется экспертная оценка протокола.")
    return {"metadata": metadata, "supported": supported, "specialised_library": specialised,
            "rna_library": rna, "assumptions": [] if platform else ["short_illumina_reads"],
            "warnings": warnings}


class Evidence:
    def __init__(self, context):
        self.context = context
        self.findings = []
        self.actions = []

    def add(self, code, side, source, values, units, explanation, severity="info", region=None):
        finding = {"id": f"{side}.{code}.{len(self.findings) + 1}", "code": code, "source": source,
                   "values": values, "units": units, "side": side, "region": region,
                   "severity": severity, "explanation": explanation}
        self.findings.append(finding)
        return finding

    def action(self, kind, finding, strength, title, explanation, limits=()):
        limits = list(limits)
        if kind in ("ADAPTER_TRIMMING", "QUALITY_TRIMMING", "N_FILTERING"):
            if not self.context["supported"]:
                kind, strength = "INVESTIGATION", "CONSIDER"
                title = "Проверить применимость обработки к указанной платформе/библиотеке"
                limits.append("Стандартные правила триммирования не применены к неподдерживаемому контексту.")
            elif self.context["specialised_library"]:
                strength = "CONSIDER"
                limits.append("Нужна проверка протокола small RNA/ампликонной/таргетной библиотеки.")
        self.actions.append({"type": kind, "side": finding["side"], "strength": strength,
                             "summary": title, "explanation": explanation,
                             "finding_ids": [finding["id"]], "limitations": limits})


def _region(rows):
    return {"start": rows[0]["start"], "end": rows[-1]["end"], "bins": len(rows), "bases": span(rows)}


def _poly_label(name):
    compact = re.sub(r"[^a-z]", "", name.lower())
    return compact.startswith(("polya", "polyg"))


def _read_rules(side, report, m, cfg, evidence):
    a, q, n = cfg["adapter"], cfg["quality"], cfg["n_content"]
    lengths = m["length"]
    derived = {}
    if lengths:
        nonzero = [r for r in lengths if r["count"] > 0]
        total = sum(r["count"] for r in nonzero)
        threshold = cfg["length"]["short_bases"]
        lower = 100 * sum(r["count"] for r in nonzero if r["end"] < threshold) / total
        upper = 100 * sum(r["count"] for r in nonzero if r["start"] < threshold) / total
        derived["length"] = {"minimum": min(r["start"] for r in nonzero), "maximum": max(r["end"] for r in nonzero),
                             "short_threshold_bases": threshold, "short_percent_lower": lower, "short_percent_upper": upper}
        variable = derived["length"]["minimum"] != derived["length"]["maximum"]
        if variable or upper >= cfg["length"]["short_fraction_percent"]:
            f = evidence.add("LENGTH_CONTEXT", side, MODULES["length"], derived["length"],
                {"minimum": "nt", "maximum": "nt", "short_percent_lower": "% reads", "short_percent_upper": "% reads"},
                "Распределение длин ограничивает интерпретацию хвоста. Переменная длина не доказывает предшествующий тримминг.")
            if upper >= cfg["length"]["short_fraction_percent"]:
                evidence.action("INVESTIGATION", f, "CONSIDER", "Проверить допустимую длину для дальнейшего анализа",
                    "Возможна существенная доля коротких прочтений; дополнительное укорачивание требует учёта назначения данных.",
                    ["Для интервальных длин приведены границы доли, без предположения о распределении внутри бина.",
                     "Короткие фрагменты small RNA могут быть целевым продуктом."])
    if m["adapter"]:
        traces = {}
        for name in m["adapter"][0]["values"]:
            rows = m["adapter"]
            affected = [r for r in rows if r["values"][name] >= a["consider_percent"]]
            traces[name] = {"final_percent": rows[-1]["values"][name],
                            "first_percent": rows[0]["values"][name],
                            "increase_percentage_points": rows[-1]["values"][name] - rows[0]["values"][name],
                            "first_threshold_bin": _region(affected[:1]) if affected else None,
                            "signal_class": "homopolymer" if _poly_label(name) else "adapter_match"}
        adapters = {name: trace for name, trace in traces.items() if trace["signal_class"] == "adapter_match"}
        peak = max((trace["final_percent"] for trace in adapters.values()), default=None)
        derived["adapter"] = {"traces": traces, "max_single_adapter_percent": peak,
                              "combined_adapter_percent": None, "literal_adapter_sequences": None}
        if peak is not None and peak >= a["consider_percent"]:
            strength = "RECOMMENDED" if peak > a["recommend_percent"] else "CONSIDER"
            f = evidence.add("ADAPTER_SIGNAL", side, MODULES["adapter"], derived["adapter"],
                {"max_single_adapter_percent": "% reads, cumulative", "increase_percentage_points": "percentage points"},
                "Кумулятивный сигнал адаптеров возрастает/сохраняется вдоль прочтения. Использован максимум отдельной кривой, без суммирования разных адаптеров.",
                "high" if peak > a["strong_percent"] else "warning")
            evidence.action("ADAPTER_TRIMMING", f, strength, "Удалить адаптерные последовательности" if strength == "RECOMMENDED" else "Рассмотреть удаление адаптеров",
                "Обнаружены совпадения с последовательностями, которые FastQC проверял в Adapter Content.",
                ["Название кривой не устанавливает полную последовательность адаптера и не определяет файл ILLUMINACLIP.",
                 "Доля для объединения адаптеров неизвестна; проверяются только последовательности из конфигурации FastQC."])
        for name, trace in traces.items():
            if trace["signal_class"] == "homopolymer" and trace["final_percent"] >= a["consider_percent"]:
                f = evidence.add("POLY_SIGNAL", side, MODULES["adapter"], {"name": name, **trace}, {"final_percent": "% reads, cumulative"},
                    "Сигнал polyA/polyG выделен отдельно и не трактуется как адаптер.", "warning")
                evidence.action("INVESTIGATION", f, "CONSIDER", "Проверить природу гомополимерного сигнала",
                    "PolyA может иметь биологическое происхождение; polyG требует учёта платформы и химии.")
    quality = m["quality"]
    quality_tail = None
    if quality:
        length = quality[-1]["end"]
        weight = span(quality)
        derived["quality"] = {
            "position_weighted_mean_q": math.fsum(r["mean"] * (r["end"] - r["start"] + 1) for r in quality) / weight,
            "positions_median_at_least_q30_percent": 100 * span(r for r in quality if r['median'] >= 30) / weight,
            "minimum_median_q": min(r["median"] for r in quality),
            "minimum_q1": min((r["q1"] for r in quality if r["q1"] is not None), default=None),
            "minimum_p10": min((r["p10"] for r in quality if r["p10"] is not None), default=None),
        }
        low_runs = segments(quality, lambda r: r["median"] < q["consider_q"])
        for run in low_runs:
            tail = run[-1]["end"] == length
            earlier_good = any(r["end"] < run[0]["start"] and r["median"] >= q["consider_q"] for r in quality)
            terminal_data = not lengths or max(r["end"] for r in lengths if r["count"] > 0) == length
            if tail and terminal_data and sustained(run, length, q):
                severe = next((s for s in segments(run, lambda r: r["median"] < q["recommend_q"])
                               if s[-1]["end"] == length and sustained(s, length, q)), None)
                bounds = coverage_bounds(lengths, run[-1]["end"])
                adequate = (bounds is not None and bounds["lower_percent"] >= q["min_tail_coverage_percent"]
                            and bounds['lower_reads'] >= q['min_tail_reads'])
                quality_tail = _region(run)
                f = evidence.add("LOW_QUALITY_TAIL", side, MODULES["quality"],
                    {"minimum_median_q": min(r["median"] for r in run), "median_threshold_q": q["consider_q"],
                     "tail_coverage_bounds": bounds, "severe_tail": _region(severe) if severe else None},
                    {"minimum_median_q": "Phred", "tail_coverage_bounds": "% reads"},
                    "Медиана снижена на достаточно протяжённом конечном участке; протяжённость оценена по координатам бинов.",
                    "high" if severe else "warning", quality_tail)
                evidence.action("QUALITY_TRIMMING", f, "RECOMMENDED" if severe and adequate and earlier_good else "CONSIDER",
                    "Рассмотреть обрезку по качеству для 3'-конца", "Подходит динамическая обрезка по качеству индивидуальных прочтений, после проверки распределения длин.",
                    ["Границы бинов не являются точными позициями обрезки."] +
                    ([] if adequate else ["Нет надёжного подтверждения достаточного покрытия конечной позиции; сила рекомендации снижена."]))
            else:
                f = evidence.add("LOCAL_OR_GLOBAL_LOW_QUALITY", side, MODULES["quality"],
                    {"minimum_median_q": min(r["median"] for r in run), "sustained": sustained(run, length, q)},
                    {"minimum_median_q": "Phred"},
                    "Локальный провал, короткий участок или общее низкое качество требуют отдельной проверки.",
                    "warning", _region(run))
                evidence.action("INVESTIGATION", f, "CONSIDER", "Проверить локальное или общее снижение качества",
                    "Автоматическая обрезка конца может удалить последующие качественные основания; проверьте также Per tile quality.")
    if m["n_content"]:
        rows = m["n_content"]
        runs = segments(rows, lambda r: r["percent"] > n["notice_percent"])
        derived["n_content"] = {"maximum_percent": max(r["percent"] for r in rows)}
        for run in runs:
            persistence = sustained(run, rows[-1]["end"], n) and len(run) >= n['min_bins']
            overlap = bool(quality_tail and run[-1]["end"] >= quality_tail["start"] and run[0]["start"] <= quality_tail["end"])
            maximum = max(r["percent"] for r in run)
            bounds = coverage_bounds(lengths, run[-1]["end"])
            f = evidence.add("N_CONTENT", side, MODULES["n_content"],
                {"maximum_percent": maximum, "sustained": persistence, "overlaps_low_quality_tail": overlap,
                 "coverage_bounds": bounds}, {"maximum_percent": "% bases at position", "coverage_bounds": "% reads"},
                "Повышена доля неопределённых оснований по позициям; это не доля прочтений, которую нужно удалить.",
                "high" if maximum > n["strong_percent"] else "warning", _region(run))
            if persistence and bounds and bounds["lower_percent"] >= q["min_tail_coverage_percent"]:
                evidence.action("N_FILTERING", f, "CONSIDER", "Рассмотреть фильтрацию по N с учётом качества и длин",
                    "Устойчивый N-сигнал требует проверки правил фильтрации на индивидуальных прочтениях; массовое отбрасывание не задано.",
                    ["FastQC не сообщает распределение числа N по отдельным прочтениям; точный порог и доля потерь не вычисляются."])
            else:
                evidence.action("INVESTIGATION", f, "CONSIDER", "Проверить локальный N-сигнал и покрытие позиции",
                    "Один бин или редкий длинный хвост не обосновывают массовое отбрасывание прочтений.")
    for row in m["overrepresented"] or []:
        if row["percent"] < cfg["diagnostic"]["overrepresented_percent"]:
            continue
        source = row["possible_source"].lower()
        poly = _poly_label(source) or (len(set(row["sequence"].upper())) == 1 and row["sequence"].upper()[0] in "AG")
        technical = not poly and any(word in source for word in ("adapter", "primer", "illumina", "nextera", "truseq"))
        f = evidence.add("OVERREPRESENTED_SEQUENCE", side, MODULES["overrepresented"],
            {**row, "technical_match_suspected": technical, "homopolymer": poly},
            {"percent": "% reads", "count": "reads"},
            "Повышенная представленность может иметь техническую или биологическую причину; Possible Source — предполагаемое совпадение.", "warning")
        evidence.action("INVESTIGATION", f, "CONSIDER", "Проверить происхождение высокопредставленной последовательности",
            "Сверьте предполагаемый источник с протоколом библиотеки; не удаляйте все такие последовательности автоматически.",
            ["Совпадение FastQC не доказывает конкретный адаптер. Биологические последовательности могут быть ожидаемо частыми."])
    if m["base_content"]:
        rows = m["base_content"]
        affected = [r for r in rows if max(abs(r["A"] - r["T"]), abs(r["G"] - r["C"])) > cfg["diagnostic"]["base_imbalance_percent"]]
        if affected:
            f = evidence.add("BASE_COMPOSITION_BIAS", side, MODULES["base_content"],
                {"max_complement_difference": max(max(abs(r["A"]-r["T"]), abs(r["G"]-r["C"])) for r in affected),
                 "affected_bins": [{"start": r["start"], "end": r["end"]} for r in affected]},
                {"max_complement_difference": "percentage points"},
                "Состав оснований неравномерен. Это может отражать праймирование, отбор библиотеки или биологию.", "warning")
            evidence.action("INVESTIGATION", f, "CONSIDER", "Проверить смещение состава оснований",
                "Неравномерность A/T/G/C сама по себе не является основанием для HEADCROP.")
    if m["gc"]:
        rows = m["gc"]
        total_gc = math.fsum(r["count"] for r in rows)
        derived["gc"] = {"mean_gc_percent": math.fsum(r["gc_percent"] * (r["count"] / total_gc) for r in rows),
                         "modal_gc_percent": max(rows, key=lambda r: r["count"])["gc_percent"]}
        if report.modules[MODULES["gc"]].status != "pass":
            f = evidence.add("GC_DISTRIBUTION_FLAG", side, MODULES["gc"], derived["gc"],
                {"mean_gc_percent": "% GC", "modal_gc_percent": "% GC"},
                "FastQC отметил отклонение распределения GC. Без ожидаемого состава генома/библиотеки причину установить нельзя.", "warning")
            evidence.action("INVESTIGATION", f, "CONSIDER", "Проверить распределение GC и возможную смесь источников",
                "GC-сигнал не является самостоятельным показанием к триммированию.")
    if m["duplication"] and m["duplication"]["estimated_duplicate_percent"] > cfg["diagnostic"]["duplication_percent"]:
        f = evidence.add("HIGH_DUPLICATION", side, MODULES["duplication"], m["duplication"],
            {"estimated_duplicate_percent": "% reads, FastQC estimate"},
            "Повышена оценка дупликации FastQC; технические и биологические дубликаты здесь не разделяются.", "warning")
        evidence.action("INVESTIGATION", f, "CONSIDER", "Проверить природу дупликации",
            "Обычное триммирование не удаляет дубликаты. RNA-seq и обогащённые библиотеки могут иметь ожидаемую дупликацию.")
    if m["tile"]:
        affected = [r for r in m["tile"] if r["deviation_q"] < -cfg["diagnostic"]["tile_deviation_q"]]
        if affected:
            f = evidence.add("TILE_QUALITY", side, MODULES["tile"],
                {"minimum_deviation_q": min(r["deviation_q"] for r in affected), "affected_tile_bins": affected},
                {"minimum_deviation_q": "Phred difference from position mean"},
                "В отдельных тайлах качество ниже среднего по соответствующим позициям; это локальная техническая проблема.", "warning")
            evidence.action("INVESTIGATION", f, "CONSIDER", "Проверить тайлы и параметры секвенирования",
                "Обрезка концов не назначается автоматически по тайловому отклонению.")
    return derived


def _recommendations(evidence):
    """Translate diagnosed evidence into actions, without trimming parameters."""
    grouped = {}
    for action in evidence.actions:
        key = (action["side"], action["type"], action["summary"])
        if key not in grouped:
            grouped[key] = dict(action)
        else:
            item = grouped[key]
            item["finding_ids"].extend(action["finding_ids"])
            item["limitations"] = list(dict.fromkeys(item["limitations"] + action["limitations"]))
            if action["strength"] == "RECOMMENDED":
                item["strength"] = "RECOMMENDED"
    return [{"id": f"recommendation-{i}", **action} for i, action in enumerate(grouped.values(), 1)]


def _decision(recommendations, insufficient=False):
    if insufficient:
        return "INSUFFICIENT_DATA"
    actions = [r for r in recommendations if r["type"] in ("ADAPTER_TRIMMING", "QUALITY_TRIMMING", "N_FILTERING")]
    if any(r["strength"] == "RECOMMENDED" for r in actions):
        return "RECOMMENDED"
    return "CONSIDER" if actions else "NOT_INDICATED"


def analyze_reports(r1, r2=None, *, mode=None, sample_id=None, metadata=None, config=None):
    """Accept paths or parsed Report objects. Return deterministic JSON-compatible data.

    Paths are explicit; filenames are never used to infer pairing. A known PE with
    an omitted R2 is a successful partial analysis (INSUFFICIENT_DATA).
    """
    cfg = load_config(overrides=config) if config is not None else load_config()
    metadata = validate_metadata(metadata)
    if sample_id is not None and (not isinstance(sample_id, str) or not sample_id.strip()):
        raise ArgumentError("sample_id должен быть непустой строкой")
    if mode is not None and mode not in ("se", "pe"):
        raise ArgumentError("mode должен быть se или pe")
    if mode and metadata.get("mode") and mode != metadata["mode"]:
        raise ArgumentError("Режим CLI противоречит metadata.mode")
    mode = mode or metadata.get("mode") or ("pe" if r2 is not None else "se")
    if mode == "se" and r2 is not None:
        raise ArgumentError("--r2 несовместим с --mode se")
    if sample_id and metadata.get("sample_id") and sample_id != metadata["sample_id"]:
        raise ArgumentError("sample-id противоречит метаданным")
    reports = {"R1" if mode == "pe" else "SE": r1 if isinstance(r1, Report) else parse_report(r1, cfg)}
    if r2 is not None:
        reports["R2"] = r2 if isinstance(r2, Report) else parse_report(r2, cfg)
        if reports["R1"].source == reports["R2"].source or reports["R1"].sha256 == reports["R2"].sha256:
            raise ArgumentError("Один и тот же отчёт нельзя передать как R1 и R2")
    sample_id = sample_id or metadata.get("sample_id") or "sample"
    context = _context(metadata)
    context.update({"mode": mode, "pairing_basis": "explicit_arguments" if mode == "pe" else "single_report",
                    "rules": cfg, "config_sha256": hashlib.sha256(json.dumps(cfg, sort_keys=True).encode()).hexdigest(),
                    "limitations": GENERAL_LIMITS})
    evidence = Evidence(context)
    missing, warnings, read_results = [], list(context.pop("warnings")), {}
    for side, report in reports.items():
        metrics, absent = normalise(report)
        absent = [{"side": side, **item} for item in absent]
        missing.extend(absent)
        warnings.extend(f"{side}: {issue}" for issue in report.issues)
        if metrics["basic"] and metrics["basic"]["total_sequences"] == 0:
            absent.append({"side": side, "module": MODULES["basic"], "required_for_decision": True, "reason": "Отчёт содержит ноль прочтений"})
            missing.append(absent[-1])
        derived = {} if metrics["basic"] and metrics["basic"]["total_sequences"] == 0 else _read_rules(side, report, metrics, cfg, evidence)
        if metrics["adapter"] and derived.get("adapter", {}).get("max_single_adapter_percent") is None:
            item = {"side": side, "module": MODULES["adapter"], "required_for_decision": True,
                    "reason": "Присутствуют только гомополимерные кривые; адаптерный сигнал не оценён"}
            absent.append(item)
            missing.append(item)
        read_results[side] = {"metrics": metrics, "derived_metrics": derived,
                              "module_statuses": {name: module.status for name, module in report.modules.items()},
                              "data_complete": not absent and not report.issues}
    pair_incomplete = mode == "pe" and "R2" not in reports
    if pair_incomplete:
        missing.append({"side": "R2", "module": None, "required_for_decision": True, "reason": "Отчёт R2 не передан для известного PE"})
        warnings.append("Проанализирована только сторона R1; полного заключения по паре нет.")
    if mode == "pe":
        warnings.append("Принадлежность R1/R2 одному образцу задана вызывающей стороной; FastQC не позволяет проверить идентичность и порядок пар.")
    if len(read_results) == 2:
        first, second = read_results["R1"], read_results["R2"]
        basic1, basic2 = first["metrics"]["basic"], second["metrics"]["basic"]
        if basic1 and basic2 and basic1["total_sequences"] != basic2["total_sequences"]:
            pair_incomplete = True
            missing.append({"side": "R1/R2", "module": MODULES["basic"], "required_for_decision": True,
                            "reason": "Разное число прочтений R1 и R2; совместимость пары не подтверждена"})
        for metric, field, threshold, unit in (("quality", "position_weighted_mean_q", cfg["quality"]["pair_difference_q"], "Phred"),
                                                ("adapter", "max_single_adapter_percent", cfg["adapter"]["recommend_percent"], "percentage points")):
            left = first["derived_metrics"].get(metric, {}).get(field)
            right = second["derived_metrics"].get(metric, {}).get(field)
            if left is not None and right is not None and abs(left - right) >= threshold:
                evidence.add("PAIR_ASYMMETRY", "R1/R2", MODULES[metric], {"R1": left, "R2": right, "absolute_difference": abs(left-right)},
                    {"R1": unit, "R2": unit, "absolute_difference": unit}, "Стороны пары различаются; рекомендации применяются к указанной стороне, без прогноза сохранности пар.", "warning")
    recommendations = _recommendations(evidence)
    for side, read in read_results.items():
        insufficient = any(item["side"] == side and item["required_for_decision"] for item in missing) or not context["supported"]
        read["decision"] = _decision([r for r in recommendations if r["side"] == side], insufficient)
    insufficient = pair_incomplete or not context["supported"] or any(item["required_for_decision"] for item in missing)
    decision = _decision(recommendations, insufficient)
    if decision == "NOT_INDICATED":
        f = evidence.add("NO_TRIMMING_INDICATION", "R1/R2" if mode == "pe" else "SE", "core_modules",
                         {"reads_evaluated": len(reports)}, {"reads_evaluated": "report sides"}, DECISIONS[decision])
        recommendations.append({"id": f"recommendation-{len(recommendations)+1}", "type": "NO_ACTION", "side": f["side"],
                                "strength": "NOT_INDICATED", "summary": "Не назначать триммирование только по этому отчёту",
                                "explanation": DECISIONS[decision], "finding_ids": [f["id"]], "limitations": GENERAL_LIMITS[1:]})
    if decision == "INSUFFICIENT_DATA" and not recommendations:
        f = evidence.add("DATA_LIMITATION", "R1/R2" if mode == "pe" else "SE", "report_completeness",
                         {"missing_items": len(missing)}, {"missing_items": "items"}, DECISIONS[decision], "warning")
        recommendations.append({"id": "recommendation-1", "type": "INVESTIGATION", "side": f["side"],
                                "strength": "CONSIDER", "summary": "Дополнить данные или проверить применимость правил",
                                "explanation": DECISIONS[decision], "finding_ids": [f["id"]], "limitations": GENERAL_LIMITS})
    context["analysis_complete"] = not missing and not any(r.issues for r in reports.values()) and context["supported"]
    # Contextual caveats do not mean parsing failed; completeness is also explicit per read.
    context["all_core_data_available"] = not any(item["required_for_decision"] for item in missing)
    return {"schema_version": SCHEMA_VERSION, "analyzer_version": __version__, "ruleset_version": cfg["ruleset_version"],
            "sample_id": sample_id, "input_reports": [{"side": side, "path": report.source, "sha256": report.sha256,
                "source_filename": report.filename} for side, report in reports.items()],
            "fastqc_version": {side: report.version for side, report in reports.items()},
            "analysis_context": context, "decision": decision, "summary": DECISIONS[decision], "reads": read_results,
            "findings": evidence.findings, "recommendations": recommendations, "warnings": list(dict.fromkeys(warnings)),
            "missing_data": missing}
