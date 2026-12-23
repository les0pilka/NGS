#!/usr/bin/env python3
"""Сверка сохранённых таблиц HG001. Нужна только стандартная библиотека Python."""

import csv
import hashlib
import json
import math
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def number(value, digits=0):
    return f"{value:,.{digits}f}".replace(",", " ").replace(".", ",")


def require(ok, label):
    if not ok:
        raise ValueError(label)


def lines(name):
    return (ROOT / name).read_text(encoding="utf-8").splitlines()


def table(name):
    return list(csv.DictReader(lines(name), delimiter="\t"))


def data(name):
    return json.loads((ROOT / name).read_text(encoding="utf-8"))


def total(rows, field):
    return sum(int(row[field]) for row in rows)


def check_files():
    files, sources = {}, {}
    for row in table("sources.tsv"):
        name = row["file"]
        require(re.fullmatch(r"[A-Za-z0-9_.-]+\.(?:tsv|json|txt)", name), name)
        require(row["kind"] in {"copy", "extract"} and row["selection"], name)
        source, digest = row["source"], row["source_sha256"]
        require(re.fullmatch("[a-f0-9]{64}", digest), source)
        require(sources.setdefault(source, digest) == digest, source)
        require(files.setdefault(name, row["kind"]) == row["kind"], name)
        raw = (ROOT / name).read_bytes()
        require(len(raw) == int(row["bytes"]), f"{name} — размер в байтах")
        require(hashlib.sha256(raw).hexdigest() == row["sha256"], f"{name} — SHA-256")
        if row["kind"] == "copy":
            require(row["sha256"] == digest, f"{name} — копия и источник")
    require(Counter(files.values()) == {"copy": 14, "extract": 15}, "Состав sources.tsv")
    require(sources["reference/HG001.evaluation.bed"] == data("giab.json")["evaluation_bed_sha256"],
            "Контрольная сумма областей GIAB")
    print(f"Проверены размер и SHA-256 для {len(files)} файлов данных.")


def check_pairs(run, validation):
    pairs = table("pairs.tsv")
    excluded = table("excluded.tsv")
    require(len(pairs) == run["included_paired_fastq_sets"] == 27 and len(excluded) == 3,
            "Число пар файлов")
    require(len({p[k] for p in pairs + excluded for k in ("r1", "r2")}) == 60,
            "Уникальность имён FASTQ")
    require(len({p[k] for p in pairs for k in ("r1_sha256", "r2_sha256")}) == 54,
            "Уникальность контрольных сумм FASTQ")
    require(Counter(p["library"] for p in pairs) == {"U0a": 10, "U0b": 10, "U0c": 7},
            "Библиотеки")
    require({p["r1"] for p in excluded} ==
            {f"U0c_CAGATC_L002_R1_{i:03}.fastq.gz" for i in (2, 3, 4)}, "Исключённые пары")
    fastqc = {r["Filename"]: r for r in table("multiqc_fastqc.txt")}
    mapped = {r["Sample"]: r for r in table("multiqc_hg001-paired-mapping.txt")}
    require(len(fastqc) == 54 and len(mapped) == 27, "Объём таблиц MultiQC")
    for p in pairs:
        a, b = fastqc[p["r1"]], fastqc[p["r2"]]
        require(p["r1"].replace("_R1_", "_R2_") == p["r2"], p["r1"])
        key = a["Sample"].replace("_R1_", "_R1-R2_")
        raw, count = int(p["raw_reads"]), int(p["records"])
        require(float(a["Total Sequences"]) == float(b["Total Sequences"]) == raw / 2, key)
        require(raw == int(mapped[key]["input"]) and count == int(mapped[key]["mapped"]), key)
        require(math.isclose(float(mapped[key]["percent"]), 100 * count / raw), key)
        require(p["trimming"] == "skip" and p["trimmed"] == "false", key)
        require(raw * 148 == int(p["input_bases"]) and int(p["mapped_ge20"]) <= count <= raw, key)
    for q in fastqc.values():
        require(float(q["Sequence length"]) == 148 and q["per_sequence_gc_content"] == "warn"
                and q["per_base_sequence_quality"] == q["per_base_n_content"]
                == q["adapter_content"] == "pass", q["Filename"])
    quality = table("fastqc_per_base_sequence_quality_plot.txt")
    adapter = table("illumina_adapter.tsv")
    samples = {q["Sample"] for q in fastqc.values()}
    require({q["Sample"] for q in quality} == samples ==
            {q["Sample"].split(" - ")[0] for q in adapter}, "Подписи графиков FastQC")
    for end, lo, hi in (("_R1_", 32.25, 33.10), ("_R2_", 30.19, 31.49)):
        tail = [float(q["36"].split(",")[1].rstrip(")")) for q in quality if end in q["Sample"]]
        require(len(tail) == 27 and (round(min(tail), 2), round(max(tail), 2)) == (lo, hi),
                f"Качество в последней группе позиций {end}")
    peak = max(float(v.split(",")[1].rstrip(")")) for q in adapter for k, v in q.items()
               if k != "Sample")
    require(peak == 0.2778 < data("rules.json")["adapter"]["consider_percent"],
            "Доля универсального адаптера Illumina")
    groups = table("read_groups.tsv")
    require({(g["LB"], g["r1"], g["r2"]) for g in groups}
            == {(p["library"], p["r1"], p["r2"]) for p in pairs}, "Группы прочтений")
    require({g["ID"] for g in groups} == set(validation["bam"]["sampled_records_per_group"])
            and {g["SM"] for g in groups} == {"HG001"}, "Группы в выборке BAM")
    bams = table("input_bams.tsv")
    batches = table("mapq.tsv")
    require(len(bams) == run["input_bams"] == 5 and len(batches) == 4, "Входные BAM")
    require(len({b["dictionary_sha256"] for b in bams}) == 1, "Словари референса")
    for b in bams:
        subset = [p for p in pairs if p["input_bam"] == b["input_bam"]]
        require(len(subset) == int(b["pairs"]) and b["samtools_quickcheck"] == "passed"
                and total(subset, "records") == int(b["records"]) == int(b["index_mapped"]),
                f"Входной BAM {b['input_bam']}")
    require(total(batches, "skip_planned") == total(batches, "planned_pairs") == 30,
            "Решения об обрезке")
    for batch in batches:
        ids = {b["input_bam"] for b in bams if b["batch"] == batch["batch"]}
        subset = [p for p in pairs if p["input_bam"] in ids]
        require(len(subset) == int(batch["included_pairs"])
                and total(subset, "raw_reads") == int(batch["raw_reads"])
                and total(subset, "records") == int(batch["records"])
                == sum(int(batch[f"mapq_{s}"]) for s in (0, 10, 20, 30))
                and total(subset, "mapped_ge20") == int(batch["mapq_20"]) + int(batch["mapq_30"]),
                f"Партия {batch['batch']}")
    example = data("example.json")
    before, after = example["native"], example["calibrated"]
    for end in ("R1", "R2"):
        require(before["frozen_input_sha256"][f"inputs/{end}.fastq"]
                == pairs[0][end.lower() + "_sha256"], f"Исходный FASTQ {end}")
    require(before["mapq_histogram"] == {"0": int(pairs[0]["raw_reads"])}
            and {b["model_sha256"] for b in batches} == {after["model_sha256"]}, "Модель MAPQ")
    require(before["reference_sha256"] == after["reference_sha256"] == run["reference"]["sha256"]
            and before["artifacts"]["alignments.bam"]["sha256"] == after["source_bam_sha256"],
            "Референс и BAM первой пары до калибровки")
    require(before["alignments"]["eland_records"] == int(pairs[0]["raw_reads"])
            and sum(before["alignments"][end]["unique_best"] for end in ("R1", "R2"))
            == int(pairs[0]["records"]) == sum(after["mapped_mapq_histogram"].values())
            and after["verified"]["mapped_ge20"] == int(pairs[0]["mapped_ge20"]),
            "Картирование первой пары")
    raw, count = total(pairs, "raw_reads"), total(pairs, "records")
    require(raw == 197482478 and count == run["input_alignment_records"] == 159586794
            and total(pairs, "mapped_ge20") == 135263417, "Объём картирования")
    print(f"Картировано {number(count)} из {number(raw)} прочтений ({number(100 * count / raw, 2)} %).")
    return pairs


def check_bam(pairs, validation):
    flags = data("flagstat.json")["QC-passed reads"]
    duplicates = 0
    for lib in table("picard.tsv"):
        name = lib["LIBRARY"]
        reads = int(lib["UNPAIRED_READS_EXAMINED"]) + 2 * int(lib["READ_PAIRS_EXAMINED"])
        dup = int(lib["UNPAIRED_READ_DUPLICATES"]) + 2 * int(lib["READ_PAIR_DUPLICATES"])
        require(reads == total([p for p in pairs if p["library"] == name], "records")
                and round(dup / reads, 6) == float(lib["PERCENT_DUPLICATION"]), f"Picard {name}")
        duplicates += dup
    require(duplicates == flags["duplicates"] == 765589, "Число дубликатов")
    idx = [line.split("\t") for line in lines("idxstats.tsv")]
    lengths = {r[0]: int(r[1]) for r in idx if r[0] != "*"}
    require(len(lengths) == 705 and sum(int(r[2]) for r in idx) == flags["primary mapped"]
            == validation["bam"]["records_from_index"] == total(pairs, "records"),
            "Число записей по индексу")
    coverage = table("coverage.tsv")
    require({r["#rname"]: int(r["endpos"]) for r in coverage} == lengths
            and total(coverage, "numreads") == flags["primary mapped"] - duplicates, "SAMtools coverage")
    genome = sum(lengths.values())
    require(genome == 3298430636 and total(coverage, "covbases") == 2696124756, "Размер референса")
    primary = [r for r in coverage if re.fullmatch(r"NC_0000(?:0[1-9]|1[0-9]|2[0-4])\.\d+", r["#rname"])]
    require(len(primary) == 24 and total(primary, "covbases") == 2680483120, "Хромосомы 1–22, X и Y")
    for subset, expected in ((coverage, 7.13), (primary, 7.56)):
        depth = sum(float(r["meandepth"]) * int(r["endpos"]) for r in subset) / total(subset, "endpos")
        require(round(depth, 2) == expected, "Взвешенная глубина SAMtools")
    hist = [(int(float(d)), int(float(n))) for d, n in
            (l.split() for l in lines("coverage_histogram.txt")[1:])]
    bases = sum(d * n for d, n in hist)
    require(sum(n for d, n in hist) == genome and bases == flags["total"] * 148, "Глубина Qualimap")
    for threshold, expected in ((1, 81.74), (5, 72.17), (10, 31.97), (20, 0.36), (30, 0.03)):
        fraction = sum(n for d, n in hist if d >= threshold) / genome
        require(round(100 * fraction, 2) == expected, f"Покрытие от {threshold}×")
    print(f"В BAM отмечено {number(duplicates)} дубликатов. Средняя глубина Qualimap {number(bases / genome, 4)}×.")
    return lengths


def check_variants(run, validation, lengths):
    stages = table("stages.tsv")
    require(all(s["status"] == "ok" for s in stages), "Статус этапов")
    require([s["wall_seconds"] for s in stages if s["stage"] == "strelka"] == ["1870.96"],
            "Длительность этапа Strelka2")
    jobs = table("strelka_segments.tsv")
    require({l.split("\t")[0] for l in lines("chromDepth.tsv")} == set(lengths), "chromDepth")
    require(len(jobs) == len({j["taskLabel"] for j in jobs}) == 823
            and total(jobs, "gvcf_skip_header") == 822, "Задачи Strelka2")
    intervals = defaultdict(list)
    for j in jobs:
        require(j["runState"] == "complete" and j["errorCode"] == "0"
                and j["min_mapping_quality"] == "20" and j["max_indel_size"] == "49", j["taskLabel"])
        for item in j["regions"].split(","):
            seq, region = item.split(":")
            start, stop = map(int, region.split("-"))
            intervals[seq].append((start, stop))
    require(set(intervals) == set(lengths) and sum(map(len, intervals.values())) == 951,
            "Интервалы Strelka2")
    for seq, regions in intervals.items():
        last = 0
        for start, stop in sorted(regions):
            require(last + 1 == start <= stop, f"Границы интервалов {seq}")
            last = stop
        require(last == lengths[seq], f"Длина {seq}")
    v = data("variant_stats.json")
    bc = [l.split("\t") for l in lines("bcftools_stats.txt")]
    stats = {r[2].rstrip(":"): int(r[3]) for r in bc if r[0] == "SN"}
    require(stats["number of records"] == v["records"]["all"] == run["caller"]["variant_records"]
            == validation["vcf"]["records_from_index"] == sum(v["filters"].values()) == 3590801,
            "Число строк VCF")
    require(sum(int(r[3]) for r in bc if r[0] == "ST") ==
            v["types"]["all"]["SNP"] + stats["number of multiallelic SNP sites"], "Замены в VCF")
    for key, field in (("all", "records"), ("pass", "pass_records")):
        require(sum(c[field] for c in v["per_contig"].values()) == v["records"][key]
                == sum(v["types"][key].values()) == sum(v["genotypes"][key].values()),
                f"Разбиение VCF {key}")
    require(v["records"]["pass"] == v["filters"]["PASS"] == run["caller"]["PASS_records"]
            == validation["vcf"]["PASS_records"] == 935662, "Записи PASS")
    require(v["types"]["pass"] == run["variant_types_PASS"] and v["types"]["pass"]["INDEL"] == 2,
            "Типы PASS")
    print(f"Все задачи Strelka2 завершены ({len(jobs)}). "
          f"Фильтры прошли {number(v['records']['pass'])} из {number(v['records']['all'])} строк VCF.")
    return v


def check_giab(v):
    g = data("giab.json")
    chroms = g["reference"]["chromosomes"]
    require(len(chroms) == 22 and sum(g["intervals_by_chromosome"].values()) == 648870, "Участки GIAB")
    for key, value in g["reference_match"].items():
        require(sum(c[key] for c in chroms.values()) == value, f"Проверка референса {key}")
    require(g["reference_match"]["evaluation_bases"] == 2512291789
            and g["reference_match"]["different_in_bed"] == 0, "Область оценки")
    autosomal = sum(v["per_contig"][c["accession"]]["pass_records"] for c in chroms.values())
    require(autosomal == 904494, "PASS на 22 аутосомах")
    rows = table("comparison.tsv")
    classes = ("SNP", "INDEL", "OTHER")
    expected = {(s, c) for s in ("PASS", "ALL") for c in classes + ("ALL",)}
    require(len(rows) == 8 and {(r["selection"], r["class"]) for r in rows} == expected,
            "Восемь строк сравнения с GIAB")
    for selection in ("PASS", "ALL"):
        key = "strelka_" + selection.lower()
        ref = g["results"][key]
        group = {r["class"]: r for r in rows if r["selection"] == selection}
        for cls, row in group.items():
            title = f"GIAB {selection} {cls}"
            tp_ref, tp_call, fp, fn = (int(row[k]) for k in ("truth_tp", "query_tp", "query_fp", "truth_fn"))
            require((tp_ref, tp_call, fp, fn) == tuple(ref[cls][k] for k in ("truth_tp", "query_tp", "fp", "fn")), title)
            precision = tp_call / (tp_call + fp) if tp_call + fp else None
            recall = tp_ref / (tp_ref + fn) if tp_ref + fn else None
            f1 = None
            if precision is not None and recall is not None and precision + recall:
                f1 = 2 * precision * recall / (precision + recall)
            for field, metric in (("precision", precision), ("recall", recall), ("F1", f1)):
                value = ref[cls][field.lower()]
                if metric is None:
                    require(row[field] == "NA" and value is None, f"{title} {field} — ожидается NA")
                else:
                    require(row[field] == f"{metric:.8f}" and math.isclose(value, metric, rel_tol=1e-12),
                            f"{title} {field}")
        fields = ("truth_tp", "query_tp", "query_fp", "truth_fn")
        counts = tuple(int(group["ALL"][k]) for k in fields)
        require(counts == tuple(sum(int(group[c][k]) for c in classes) for k in fields),
                f"Суммы по классам {selection}")
        summary = lines("rtg_" + selection.lower() + ".txt")[-1].split()
        require(counts == tuple(map(int, summary[1:5])), f"Сводка RTG {selection}")
        require(counts[0] + counts[3] == 3722011, f"Объём эталона {selection}")
        if selection == "PASS":
            require(counts[1] + counts[2] == 870274, "PASS в областях GIAB")
        print(f"GIAB {selection} — проверены все четыре строки. "
              f"Точность {number(float(group['ALL']['precision']) * 100, 2)} %, "
              f"полнота {number(float(group['ALL']['recall']) * 100, 2)} %.")


def main():
    check_files()
    run, validation = data("run.json"), data("validation.json")
    require(validation["status"] == "passed", "Статус проверки общего BAM и VCF")
    pairs = check_pairs(run, validation)
    lengths = check_bam(pairs, validation)
    variants = check_variants(run, validation, lengths)
    check_giab(variants)


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, TypeError, KeyError, IndexError, csv.Error, ArithmeticError) as exc:
        sys.exit(f"Проверка прервана — {exc}")
