#!/usr/bin/env python3
"""Пересчёт таблицы HG001 по выходным файлам RTG vcfeval в режиме split."""

import argparse
import csv
import gzip
import sys
from collections import Counter
from pathlib import Path


MODES = (("PASS", "strelka_pass"), ("ALL", "strelka_all"))
CLASSES = ("ALL", "SNP", "INDEL", "OTHER")
# Порядок счётчиков в comparison.tsv отличается от порядка столбцов RTG.
FILES = ("tp-baseline.vcf.gz", "fn.vcf.gz", "tp.vcf.gz", "fp.vcf.gz")
HEADER = ("pipeline", "selection", "class", "truth_tp", "truth_fn",
          "query_tp", "query_fp", "precision", "recall", "F1")


def classify(ref, alt, genotype):
    """Один класс на строку по альтернативным аллелям из GT."""
    alleles = alt.split(b",")
    selected = set()
    for token in genotype.replace(b"|", b"/").split(b"/"):
        if token in (b".", b"0"):
            continue
        index = int(token)
        if not 1 <= index <= len(alleles):
            raise ValueError("Индекс GT вне списка ALT")
        selected.add(alleles[index - 1])
    if not selected:
        raise ValueError("В GT нет альтернативного аллеля")
    if any(a.startswith((b"<", b"[")) or a == b"*" or b"]" in a for a in selected):
        return "OTHER"
    if len(ref) == 1 and all(len(a) == 1 for a in selected):
        return "SNP"
    if all(len(a) != len(ref) for a in selected):
        return "INDEL"
    return "OTHER"


def scan(path):
    counts = Counter()
    with gzip.open(path, "rb") as stream:
        for line in stream:
            if line.startswith(b"#CHROM\t"):
                if line.rstrip().split(b"\t")[8:] != [b"FORMAT", b"HG001"]:
                    raise ValueError(f"{path.name} — ожидается один образец HG001")
                break
        else:
            raise ValueError(f"{path.name} — нет заголовка VCF")
        for number, line in enumerate(stream, 1):
            try:
                fields = line.rstrip(b"\r\n").split(b"\t")
                gt_index = fields[8].split(b":").index(b"GT")
                genotype = fields[9].split(b":")[gt_index]
                counts[classify(fields[3], fields[4], genotype)] += 1
            except (ValueError, IndexError):
                raise ValueError(f"{path.name} — проверьте запись № {number} и поле GT") from None
    counts["ALL"] = sum(counts.values())
    return counts


def summary_counts(path):
    rows = [line.split() for line in path.read_text(encoding="utf-8").splitlines()
            if line.strip().startswith("None ")]
    if len(rows) != 1 or len(rows[0]) != 8:
        raise ValueError(f"{path.name} — ожидается одна строка None")
    truth_tp, query_tp, query_fp, truth_fn = map(int, rows[0][1:5])
    return truth_tp, truth_fn, query_tp, query_fp


def metrics(truth_tp, truth_fn, query_tp, query_fp):
    actual = truth_tp + truth_fn
    predicted = query_tp + query_fp
    p = query_tp / predicted if predicted else None
    r = truth_tp / actual if actual else None
    f1 = None
    if p is not None and r is not None:
        f1 = 2 * p * r / (p + r) if p + r else 0.0
    return ["NA" if v is None else f"{v:.8f}" for v in (p, r, f1)]


def recount(root, summaries):
    rows = []
    for mode, name in MODES:
        directory = root / name
        summary = directory / "summary.txt"
        if summaries:
            counts = {"ALL": summary_counts(root / f"rtg_{mode.lower()}.txt")}
        else:
            columns = [scan(directory / filename) for filename in FILES]
            counts = {kind: tuple(c[kind] for c in columns) for kind in CLASSES}
            if summary.exists() and counts["ALL"] != summary_counts(summary):
                raise ValueError(f"{mode} — итоги VCF расходятся с summary.txt")
        for kind, row in counts.items():
            rows.append(("SeqMap-Strelka2", mode, kind, *row, *metrics(*row)))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, help="Каталог с strelka_pass и strelka_all или Evidence")
    parser.add_argument("--summaries", action="store_true",
                        help="Пересчитать только две строки ALL по rtg_pass.txt и rtg_all.txt")
    args = parser.parse_args()
    try:
        rows = recount(args.root, args.summaries)
    except (OSError, EOFError, ValueError) as error:
        parser.exit(1, f"Ошибка чтения данных — {error}\n")
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(HEADER)
    writer.writerows(rows)


if __name__ == "__main__":
    main()
