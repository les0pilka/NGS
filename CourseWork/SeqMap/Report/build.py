"""Сборка одностраничного офлайн-отчёта из проверенных данных HG001."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
EVIDENCE = ROOT / "Evidence"


def read(path):
    return path.read_text(encoding="utf-8")


def rows(path):
    return list(csv.DictReader(read(path).splitlines(), delimiter="\t"))


def ensure(ok, path):
    if not ok:
        raise ValueError(f"Не прошла проверка {path}")


def validate_inputs():
    fastq = rows(ROOT / "Inputs/fastq.tsv")
    known = {}
    for name, subset in [("pairs", "included"), ("excluded", "excluded")]:
        for row in rows(EVIDENCE / (name + ".tsv")):
            for mate in ("r1", "r2"):
                known[row[mate]] = subset, row.get(mate + "_sha256", "-")
    ensure(len(fastq) == len(known) == 60 and {r["file"] for r in fastq} == known.keys(), "60 FASTQ")
    for f in fastq:
        name = f["file"]
        ensure((f["analysis"], f["sha256_fastq"]) == known[name] and
               len(bytes.fromhex(f["sha256_gz"])) == 32 and int(f["bytes_gz"]) > 0 and
               f["url"].endswith("/Sample_" + name[:3] + "/" + name), name)
    qc = ROOT / "Inputs/FastQC"
    for line in read(qc / "SHA256SUMS").splitlines():
        digest, name = line.split()
        ensure(hashlib.sha256((qc / name).read_bytes()).hexdigest() == digest, name)
    manifest = json.loads(read(ROOT / "manifest.json"))
    run = json.loads(read(EVIDENCE / "run.json"))
    files = {item["name"]: item for item in manifest["files"]}
    for item in run["files"]:
        name = Path(item["path"]).name
        if name in files:
            ensure(item["sha256"] == files[name]["sha256"] and item["bytes"] == files[name]["size"], name)
        else:
            ensure(hashlib.sha256((ROOT / name).read_bytes()).hexdigest() == item["sha256"], name)


def dataset():
    pairs = []
    for row in rows(EVIDENCE / "pairs.tsv"):
        pairs.append([row["r1"].split("_R1_")[0] + "_" + row["r1"].split("_R1_")[1][:3],
                      int(row["raw_reads"]), int(row["records"]), int(row["mapped_ge20"])])
    results = json.loads(read(EVIDENCE / "giab.json"))["results"]
    coverage = rows(ROOT / "Qualimap/genome_fraction_coverage.txt")
    hist = rows(EVIDENCE / "coverage_histogram.txt")
    bins = {int(float(r["#Coverage"])): int(float(r["Number of genomic locations"])) for r in hist}
    values = []
    for i, row in enumerate(coverage, 1):
        percent = 100 * sum(n for depth, n in bins.items() if depth >= i) / sum(bins.values())
        ensure(float(row["#Coverage (X)"]) == i and abs(percent - float(row["Coverage"])) < 1e-8,
               "Qualimap, порог " + str(i))
        values.append(round(percent, 8))
    return {"pairs": pairs, "coverage": values, "bench": results}


def review_bundle(check):
    """Пакет для просмотра и пересчёта таблиц без Git, LFS и установки программ анализа."""
    names = {r["file"] for r in rows(EVIDENCE / "sources.tsv")}
    names.update({"sources.tsv", "check.py", "README.md"})
    files = {"HG001/" + p.relative_to(ROOT).as_posix(): p.read_bytes()
             for p in [ROOT / "report.html", ROOT / "Inputs/fastq.tsv",
                       HERE / "workflow.svg", *(EVIDENCE / name for name in sorted(names))]}
    files["HG001/README.txt"] = (
        "HG001 · SeqMap → Strelka2\n\n"
        "Распакуйте архив целиком. Откройте report.html в браузере.\n"
        "Схема анализа находится в Report/workflow.svg.\n"
        "В Inputs/fastq.tsv приведены ссылки и контрольные суммы входов.\n"
        "В Evidence/README.md указаны источники промежуточных результатов.\n\n"
        "Проверить расчёты из папки HG001 с Python 3.8 или новее\n"
        "python3 Evidence/check.py\n"
        "В Windows можно использовать py Evidence/check.py\n\n"
        "Полный отчёт, исходный код и способ повторить оценку по GIAB\n"
        "https://github.com/les0pilka/NGS/tree/main/CourseWork/SeqMap/\n"
    ).encode("utf-8")
    target = ROOT / "HG001-review.zip"
    if not check:
        with ZipFile(target, "w") as z:
            for name, data in files.items():
                entry = ZipInfo(name)
                entry.create_system = 3
                entry.external_attr = 0o100644 << 16
                z.writestr(entry, data, compress_type=ZIP_DEFLATED, compresslevel=9)
    with ZipFile(target) as z:
        ensure(z.namelist() == list(files), "состав архива")
        for name, data in files.items():
            ensure(z.read(name) == data, name)
    print(f"В архиве {target.name} проверено файлов — {len(files)}.")


def main():
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("--check", action="store_true", help="сверить готовую страницу без перезаписи")
    opt = args.parse_args()
    subprocess.run([sys.executable, "-B", str(EVIDENCE / "check.py")], check=True)
    validate_inputs()
    payload = json.dumps(dataset(), ensure_ascii=True, separators=(",", ":"), allow_nan=False)
    template = read(HERE / "template.html")
    ensure(template.count("/*INPUT_DATA*/") == 1, "маркер данных")
    page = template.replace("/*INPUT_DATA*/", payload.replace("<", r"\u003c")).encode()
    target = ROOT / "report.html"
    if opt.check:
        ensure(target.read_bytes() == page, "report.html, пересоберите страницу")
        print("Таблицы, индексы, MultiQC и встроенные данные отчёта согласованы.")
    else:
        target.write_bytes(page)
        print(f"Собран {target.name} ({len(page)} байт).")
    review_bundle(opt.check)


if __name__ == "__main__":
    main()
