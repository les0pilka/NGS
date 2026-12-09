"""Exploratory trimming plans. No FASTQ reading and no execution of tools."""
from __future__ import annotations

import hashlib
import json
import math
import re
from pathlib import Path

from .config import load_config
from .errors import ArgumentError
from .reporting import atomic_write, json_text

PLAN_VERSION = "1.1.0"

# Supported profile ceilings, not scientific thresholds. fastp's help has
# advertised a larger range, but the tested 1.4.0 binary rejects >Q30.
# Other profiles stay within the configured Q1-Q40 range, without asserting
# that the corresponding executables reject all larger values.
TOOL_QUALITY_LIMITS = {"fastp": 30, "trimmomatic": 40, "trim-galore": 40,
                       "cutadapt": 40, "bbduk": 40, "sickle-trim": 40}
TRIMMERS = tuple(TOOL_QUALITY_LIMITS)
QUALITY_METHODS = {"fastp": "cut_right sliding window", "trimmomatic": "SLIDINGWINDOW",
                   "trim-galore": "Cutadapt 3-prime quality trimming", "cutadapt": "3-prime quality trimming",
                   "bbduk": "qtrim=r", "sickle-trim": "adaptive window, 3-prime only (-x)"}


def _interpolate(left, right, part):
    return int(math.floor(left + (right - left) * part + 0.5))


def make_variant_plan(analysis, count, tool="fastp"):
    """Return ordered weaker / candidate / stronger variants, or an explicit block.

    The candidate is a heuristic starting point, not an empirically optimum result.
    For an even count there is one more weaker variant than stronger variants.
    """
    if tool not in TRIMMERS:
        raise ArgumentError("Программа вариантов: " + ", ".join(TRIMMERS))
    cfg = load_config(overrides=analysis["analysis_context"]["rules"])
    v = cfg["variants"]
    if isinstance(count, bool) or not isinstance(count, int) or not 1 <= count <= v["max_count"]:
        raise ArgumentError(f"Число вариантов должно быть от 1 до {v['max_count']}")
    weaker = count // 2
    stronger = count - weaker - 1
    context = analysis["analysis_context"]
    types = {r["type"] for r in analysis["recommendations"]}
    adapters = context["metadata"].get("adapters", [])
    needs_adapters = "ADAPTER_TRIMMING" in types
    adapter_policy = "provided" if needs_adapters and adapters else "auto" if needs_adapters and tool == "fastp" else "off"
    if tool == "trim-galore":
        adapter_policy = "provided" if adapters else "auto"
    blocked = []
    if not context["supported"]:
        blocked.append("Контекст эксперимента не поддерживается стандартным профилем коротких Illumina-прочтений.")
    if analysis["decision"] == "INSUFFICIENT_DATA" or not context["all_core_data_available"]:
        required = [m for m in analysis["missing_data"] if m["required_for_decision"]]
        blocked.extend(f"{m['side']}: {m['module'] or 'отчёт'} — {m['reason']}" for m in required)
        if not required and context["supported"]:
            blocked.append("Недостаточно основных данных для построения вариантов.")
    if context["specialised_library"]:
        blocked.append("Для small RNA/ампликонной/таргетной библиотеки сначала требуется профиль, учитывающий протокол.")
    if needs_adapters and tool in ("trimmomatic", "cutadapt", "bbduk") and not adapters:
        blocked.append(f"Для удаления адаптеров {tool} нужны подтверждённые последовательности metadata.adapters; можно выбрать fastp с автоопределением.")
    if needs_adapters and tool == "sickle-trim":
        blocked.append("sickle-trim обрезает по качеству, но не удаляет адаптеры; выберите другую программу для полного плана.")
    if tool == "trim-galore" and adapter_policy == "provided" and len(adapters) != 1:
        blocked.append("Trim Galore: этот профиль поддерживает одну подтверждённую последовательность для обеих сторон; принадлежность нескольких адаптеров R1/R2 не задана.")
    if tool == "bbduk" and adapter_policy == "provided" and any(len(a['sequence']) < 11 for a in adapters):
        blocked.append("BBDuk: подтверждённый адаптер короче минимального k-mer 11; требуется отдельный профиль.")
    if any(not any(known in (r["metrics"]["basic"].get("encoding") or "") for known in ("Sanger", "Illumina 1.8", "Illumina 1.9"))
           or any(old in (r["metrics"]["basic"].get("encoding") or "") for old in ("64", "Illumina 1.3", "Illumina 1.5", "Solexa"))
           for r in analysis["reads"].values() if r["metrics"]["basic"]):
        blocked.append("Готовые профили вариантов используют Phred+33; сначала требуется согласовать кодировку качества.")
    plan = {"plan_version": PLAN_VERSION, "status": "blocked" if blocked else "ready", "tool": tool,
            "mode": context["mode"], "requested_count": count, "weaker_count": weaker,
            "candidate_index": weaker + 1, "stronger_count": stronger, "blocked_reasons": blocked,
            "basis_finding_ids": [f["id"] for f in analysis["findings"] if f["code"] in ("LOW_QUALITY_TAIL", "ADAPTER_SIGNAL", "LENGTH_CONTEXT")],
            "assumptions": ["Центральный вариант предположительно оптимальный только как исходная гипотеза; оптимальность не проверена.",
                            "Слабее/сильнее означает порядок параметров, а не гарантированную долю сохраняемых чтений.",
                            "Каждый вариант применяется к исходным данным независимо; точные потери неизвестны."],
            "variants": []}
    if tool == "trim-galore":
        plan["assumptions"].append("Trim Galore выполняет удаление адаптеров: автоопределение либо одна подтверждённая последовательность; режим без удаления адаптеров здесь не поддерживается.")
    if blocked:
        return plan
    central_q = v["tail_quality"] if "QUALITY_TRIMMING" in types else v["baseline_quality"]
    maximum_quality = min(v["maximum_quality"], TOOL_QUALITY_LIMITS[tool])
    if not v["minimum_quality"] <= central_q <= maximum_quality:
        raise ArgumentError(f"Профиль {tool}: центральный порог Q{central_q} не входит в допустимый диапазон Q{v['minimum_quality']}–Q{maximum_quality}")
    plan["quality_constraints"] = {"tool_maximum": 30 if tool == 'fastp' else None,
                                   "configured_maximum": v["maximum_quality"], "effective_maximum": maximum_quality}
    if tool != 'fastp':
        plan["quality_constraints"]["profile_maximum"] = TOOL_QUALITY_LIMITS[tool]
    if tool == 'bbduk':
        plan["assumptions"].append("BBDuk по умолчанию нормализует качество N к Q0; это поведение инструмента, а не оценка анализатора.")
    if maximum_quality < v["maximum_quality"]:
        plan["assumptions"].append(f"Верхний порог вариантов ограничен Q{maximum_quality} по допустимым параметрам {tool}; это ограничение программы, а не вывод о качестве данных.")
    if weaker > central_q - v["minimum_quality"] or stronger > maximum_quality - central_q:
        raise ArgumentError("При этих порогах слишком много вариантов для различных целочисленных значений качества")
    median_lengths = []
    for read in analysis["reads"].values():
        rows = read["metrics"]["length"]
        if not rows:
            raise ArgumentError("Для вариантов необходимо распределение длин каждой стороны")
        midpoint = sum(r["count"] for r in rows) / 2
        cumulative = 0
        for row in sorted(rows, key=lambda r: r["start"]):
            cumulative += row["count"]
            if cumulative >= midpoint:
                median_lengths.append(max(1, row["start"]))
                break
    typical_length = min(median_lengths)
    central_length = max(1, min(v["baseline_min_length"], typical_length // 2))
    weak_length = max(1, math.floor(central_length * v["weak_length_factor"]))
    strong_length = min(typical_length, max(central_length, math.ceil(central_length * v["strong_length_factor"])))
    for index in range(count):
        if index < weaker:
            part = index / weaker
            quality = _interpolate(v["minimum_quality"], central_q, part)
            minimum = _interpolate(weak_length, central_length, part)
            role = "weaker"
            label = "Минимальный" if index == 0 else "Слабый"
        elif index == weaker:
            quality, minimum, role, label = central_q, central_length, "candidate", "Предположительно оптимальный"
        else:
            part = (index - weaker) / stronger
            quality = _interpolate(central_q, maximum_quality, part)
            minimum = _interpolate(central_length, strong_length, part)
            role = "stronger"
            label = "Чрезмерный (контроль)" if index == count - 1 else "Сильный"
        plan["variants"].append({"index": index + 1, "id": f"variant-{index+1:02d}-{role}", "role": role, "label": label,
            "parameters": {"window_size": v["window_size"], "quality_threshold": quality, "minimum_length": minimum,
                           "quality_method": QUALITY_METHODS[tool],
                           "adapter_policy": adapter_policy, "adapter_sequences": [a["sequence"].upper() for a in adapters] if adapter_policy == "provided" else []},
            "rationale": f"Сетка вокруг Q{central_q} по конфигурации и рекомендациям; базовая минимальная длина ограничена половиной нижней границы медианного бина длин.",
            "limitations": ["Это экспериментальный профиль, требующий сравнения результатов после обработки.",
                            "Профили разных программ не эквивалентны; window_size применяется только в fastp и Trimmomatic. У Sickle размер окна адаптивный."]})
    if "N_FILTERING" in types:
        plan["assumptions"].append("Специальный порог числа N по агрегированным данным не вычисляется; у fastp действует стандартный фильтр N, у Trimmomatic отдельный N-фильтр не добавлен.")
    if analysis["decision"] == "NOT_INDICATED":
        plan["assumptions"].append("Значимых показаний к триммированию не найдено; варианты созданы по явному запросу как эксперимент.")
    return plan


def load_analysis(path):
    """Bounded JSON loading for the Bash bridge; not a free-text protocol."""
    try:
        with Path(path).open("rb") as stream:
            data = stream.read(64 * 1024 * 1024 + 1)
        if len(data) > 64 * 1024 * 1024:
            raise ValueError("Слишком большой JSON анализа")
        result = json.loads(data)
        if isinstance(result, dict) and result.get('result_type') == 'fastqc.analysis':
            result = result['extensions']['ngsme.legacy']
        if not isinstance(result, dict) or "variant_plan" not in result:
            raise ValueError("Нет variant_plan")
        plan = result["variant_plan"]
        if plan.get('plan_version') != PLAN_VERSION:
            raise ValueError('Версия плана устарела; повторите анализ готовых ZIP для выбранной программы')
        # Recompute from quantitative analysis/context to reject modified parameters.
        expected = make_variant_plan(result, plan["requested_count"], plan["tool"])
        if plan != expected:
            raise ValueError("План вариантов не соответствует анализу и конфигурации")
        return result
    except (OSError, ValueError, KeyError, TypeError, RecursionError, AttributeError, IndexError) as error:
        raise ArgumentError(f"Некорректный план: {error}") from error


def export_variant(analysis_path, index, output):
    """Materialise one numeric settings file and an optional confirmed FASTA.

    Bash reads JSON and constructs its own fixed command argument arrays. No shell
    command, executable path or input path is accepted from a report.
    """
    result = load_analysis(analysis_path)
    plan = result["variant_plan"]
    if plan["status"] != "ready" or not 1 <= index <= len(plan["variants"]):
        raise ArgumentError("Вариант недоступен")
    variant = plan["variants"][index-1]
    p = variant["parameters"]
    if any(not re.fullmatch(r"[ACGTN]+", s) for s in p["adapter_sequences"]):
        raise ArgumentError("Некорректная последовательность адаптера")
    target = Path(output)
    if (target.resolve() == Path(analysis_path).resolve() or
            (p["adapter_sequences"] and target.with_suffix(".adapters.fa").resolve() == Path(analysis_path).resolve())):
        raise ArgumentError("Настройки не должны перезаписывать анализ")
    settings = {"plan_version": PLAN_VERSION, "tool": plan["tool"], "mode": plan["mode"], **variant,
                "analysis_sha256": hashlib.sha256(Path(analysis_path).read_bytes()).hexdigest()}
    atomic_write(target, json_text(settings))
    if p["adapter_sequences"]:
        fasta = "".join(f">confirmed_{i}\n{s}\n" for i, s in enumerate(p["adapter_sequences"], 1))
        atomic_write(target.with_suffix(".adapters.fa"), fasta)
    return settings
