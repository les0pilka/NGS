"""Сверить итоговый VCF HG001 с манифестом и сводками без внешних программ."""
import argparse
import csv
import gzip
import hashlib
import json
from collections import Counter
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
NAME = "HG001.variants.vcf.gz"


def require(test, reason):
    if not test:
        raise ValueError(reason)


def main():
    options = argparse.ArgumentParser(description=__doc__)
    options.add_argument("vcf", nargs="?", type=Path, default=ROOT / NAME)
    path = options.parse_args().vcf
    manifest = json.loads((ROOT / "manifest.json").read_text(encoding="utf-8"))
    spec = next(row for row in manifest["files"] if row["name"] == NAME)
    expected = json.loads((ROOT / "Evidence/variant_stats.json").read_text(encoding="utf-8"))
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        if stream.read(42).startswith(b"version https://git-lfs.github.com/"):
            raise ValueError("Передан указатель Git LFS. Скачайте сам VCF по ссылке в README.")
        stream.seek(0)
        require(path.stat().st_size == spec["size"], "Размер VCF отличается от манифеста")
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
    require(digest.hexdigest() == spec["sha256"], "SHA-256 не совпал с манифестом")
    print("Размер и SHA-256 совпали с манифестом.")
    with (ROOT / "Benchmark/chr-aliases.tsv").open(encoding="utf-8") as stream:
        autosomes = {r[0].encode() for r in csv.reader(stream, delimiter="\t")}
    require(len(autosomes) == 22, "Ожидаются 22 аутосомы")
    filters = Counter()
    n_auto = alt = passed = 0
    with gzip.open(path, "rb") as stream:
        for line in stream:
            if line.startswith(b"#"):
                if line.startswith(b"#CHROM"):
                    require(line.split()[9:] == [b"HG001"], "Неверный образец")
                continue
            fields = line.rstrip().split(b"\t")
            filters[fields[6].decode("ascii")] += 1
            if fields[0] in autosomes:
                n_auto += 1
                gt = fields[9].split(b":")[fields[8].split(b":").index(b"GT")]
                if any(a not in (b"0", b".") for a in gt.replace(b"|", b"/").split(b"/")):
                    alt += 1
                    passed += fields[6] == b"PASS"
    require(dict(filters) == expected["filters"], "Распределение FILTER отличается от сводки")
    require((n_auto, alt, passed) == (3455157, 3455145, 904494), "Не совпал отбор генотипов")
    print(f"Строк VCF — {sum(filters.values())}, из них PASS — {filters['PASS']}.")
    print(f"На аутосомах — {n_auto}, с альтернативным аллелем — {alt}, из них PASS — {passed}.")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, KeyError, IndexError, EOFError) as exc:
        sys.exit(f"Ошибка проверки — {exc}")
