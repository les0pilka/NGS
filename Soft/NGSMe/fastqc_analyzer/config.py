"""Validated, versioned rule settings and experimental metadata."""
from __future__ import annotations

import copy
import json
import math
from importlib.resources import files
from pathlib import Path

from .errors import ArgumentError


def read_json(path):
    try:
        if Path(path).stat().st_size > 1024 * 1024:
            raise ArgumentError(f"Слишком большой JSON: {path}")
        def unique(pairs):
            result = {}
            for key, value in pairs:
                if key in result:
                    raise ValueError(f"Повторяющийся ключ: {key}")
                result[key] = value
            return result
        value = json.loads(Path(path).read_text(encoding="utf-8-sig"), object_pairs_hook=unique,
                           parse_constant=lambda x: (_ for _ in ()).throw(ValueError(x)))
        if not isinstance(value, dict):
            raise ValueError("Ожидался JSON-объект")
        return value
    except (OSError, UnicodeError, ValueError, RecursionError) as error:
        raise ArgumentError(f"Некорректный JSON {path}: {error}") from error


def load_config(path=None, overrides=None):
    defaults = json.loads(files("fastqc_analyzer").joinpath("default_rules.json").read_text(encoding="utf-8"))
    config = copy.deepcopy(defaults)
    changes = read_json(path) if path is not None else ({} if overrides is None else overrides)
    if not isinstance(changes, dict):
        raise ArgumentError("Конфигурация должна быть объектом")
    for section, values in changes.items():
        if section not in defaults:
            raise ArgumentError(f"Неизвестная настройка: {section}")
        if section == "ruleset_version":
            if values != defaults[section]:
                raise ArgumentError("Версия правил не поддерживается")
            continue
        if not isinstance(values, dict):
            raise ArgumentError(f"Ожидался объект настроек {section}")
        for key, value in values.items():
            if key not in defaults[section]:
                raise ArgumentError(f"Неизвестная настройка: {section}.{key}")
            if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
                raise ArgumentError(f"Настройка {section}.{key} должна быть конечным числом")
            if isinstance(defaults[section][key], int) and not isinstance(value, int):
                raise ArgumentError(f"Настройка {section}.{key} должна быть целым числом")
            if value <= 0:
                raise ArgumentError(f"Настройка {section}.{key} должна быть положительной")
            if ("percent" in key and value > 100) or ("fraction" in key and "percent" not in key and value > 1):
                raise ArgumentError(f"Настройка {section}.{key} вне допустимого диапазона")
            if key.endswith("_q") and value > 93:
                raise ArgumentError(f"Настройка {section}.{key} превышает Phred 93")
            if section == "limits" and value > defaults[section][key]:
                raise ArgumentError("Ограничения безопасности можно только уменьшать")
            config[section][key] = value
    a, q, n = config["adapter"], config["quality"], config["n_content"]
    if not (a["consider_percent"] < a["recommend_percent"] < a["strong_percent"]):
        raise ArgumentError("Пороги адаптеров должны возрастать")
    if not (q["recommend_q"] < q["consider_q"] <= q["good_q"]):
        raise ArgumentError("Пороги качества должны удовлетворять recommend < consider <= good")
    if n["notice_percent"] >= n["strong_percent"]:
        raise ArgumentError("Порог выраженного N-сигнала должен быть выше диагностического")
    # min_bins is retained only to read old configuration files; coordinate span
    # controls persistence in ruleset 2.0, including a single wide bin.
    if q["min_fraction"] > q["tail_fraction"]:
        raise ArgumentError("Минимальная длина проблемной области превышает длину хвоста")
    v = config["variants"]
    if not (1 <= v["minimum_quality"] < v["baseline_quality"] <= v["tail_quality"] < v["maximum_quality"] <= 40):
        raise ArgumentError("Пороги вариантов должны возрастать в пределах Phred 1–40")
    if (v["max_count"] > 21 or v["window_size"] > 1000 or
            not 0 < v["weak_length_factor"] <= 1 or v["strong_length_factor"] < 1):
        raise ArgumentError("Некорректные границы вариантов триммирования")
    return config


def validate_metadata(value=None):
    value = copy.deepcopy({} if value is None else value)
    allowed = {"mode", "sample_id", "platform", "library_type", "study_type", "downstream_application", "adapters",
               "dataset_id", "data_state", "origins", "disabled_modules", "fastqc_settings", "trimmer_version",
               "adapter_artifact_id", "adapter_sha256", "adapter_fasta", "minimum_length", "expected_gc"}
    if not isinstance(value, dict) or set(value) - allowed:
        raise ArgumentError("Неизвестные поля метаданных; см. документацию формата")
    for key, item in value.items():
        if key in ('origins', 'fastqc_settings'):
            if not isinstance(item, dict):
                raise ArgumentError(key + ': ожидается объект')
            if key == 'origins' and any(v not in ('user', 'sra_metadata', 'config', 'assumption') for v in item.values()):
                raise ArgumentError('Неизвестное происхождение метаданных')
        elif key == 'disabled_modules':
            if not isinstance(item, list) or any(not isinstance(v, str) for v in item):
                raise ArgumentError('disabled_modules: ожидается список имён модулей')
        elif key in ('minimum_length', 'expected_gc'):
            if type(item) not in (float, int) or not math.isfinite(item) or item < 0 or (key == 'expected_gc' and item > 100):
                raise ArgumentError('Недопустимое значение ' + key)
            if key == 'minimum_length' and (type(item) is not int or item < 1):
                raise ArgumentError('minimum_length должен быть положительным целым')
        elif key == "adapters":
            if not isinstance(item, list) or any(not isinstance(a, dict) or set(a) - {"name", "sequence"}
                or not isinstance(a.get("sequence"), str) or not a["sequence"]
                or any(c not in "ACGTNacgtn" for c in a["sequence"])
                or ("name" in a and not isinstance(a["name"], str)) for a in item):
                raise ArgumentError("adapters: ожидается список {name, sequence} с последовательностями ACGTN")
        elif not isinstance(item, str) or not item.strip():
            raise ArgumentError(f"Метаданные {key} должны быть непустой строкой")
    if "mode" in value:
        value["mode"] = value["mode"].lower()
        if value["mode"] not in ("se", "pe"):
            raise ArgumentError("metadata.mode должен быть se или pe")
    return value
