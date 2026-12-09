"""Bounded ZIP/directory reader. No extraction and no execution of report content."""
from __future__ import annotations

import hashlib
import os
import re
import stat
import zipfile
import zlib
from dataclasses import dataclass, field
from pathlib import Path, PurePosixPath

from .config import load_config
from .errors import ArgumentError, ReportError


@dataclass
class Module:
    name: str
    status: str
    columns: list = field(default_factory=list)
    rows: list = field(default_factory=list)
    annotations: dict = field(default_factory=dict)
    complete: bool = True


@dataclass
class Report:
    source: str
    sha256: str
    version: str | None
    filename: str | None
    modules: dict
    summary: dict
    issues: list
    artifact_sha256: str | None = None
    data_member: str | None = None


def _read_limited(stream, limit):
    data = stream.read(limit + 1)
    if len(data) > limit:
        raise ReportError("Превышен допустимый объём текста отчёта")
    return data


def _zip_texts(path, limits):
    if path.stat().st_size > limits["max_archive_bytes"]:
        raise ReportError("Архив превышает допустимый размер")
    with zipfile.ZipFile(path) as archive:
        members = archive.infolist()
        if len(members) > limits["max_members"] or sum(i.file_size for i in members) > limits["max_total_uncompressed_bytes"]:
            raise ReportError("Архив превышает ограничения числа файлов или распакованного объёма")
        seen = set()
        for info in members:
            parts = PurePosixPath(info.filename).parts
            if (info.filename in seen or not parts or ".." in parts or "\\" in info.filename
                    or info.filename.startswith("/") or ":" in parts[0]
                    or stat.S_ISLNK(info.external_attr >> 16) or info.flag_bits & 1):
                raise ReportError("Небезопасные, повторяющиеся или зашифрованные элементы ZIP")
            seen.add(info.filename)
            if info.file_size / max(info.compress_size, 1) > limits['max_compression_ratio']:
                raise ReportError('Недопустимый коэффициент сжатия ZIP')
        data_files = [i for i in members if not i.is_dir() and PurePosixPath(i.filename).name == "fastqc_data.txt"]
        if len(data_files) != 1:
            raise ReportError("ZIP должен содержать ровно один fastqc_data.txt; смешивание отчётов запрещено")
        data = data_files[0]
        parent = PurePosixPath(data.filename).parent
        summaries = [i for i in members if not i.is_dir() and PurePosixPath(i.filename).name == "summary.txt"]
        if any(PurePosixPath(i.filename).parent != parent for i in summaries) or len(summaries) > 1:
            raise ReportError("summary.txt относится к другой папке/отчёту")
        with archive.open(data) as stream:
            data_bytes = _read_limited(stream, limits["max_text_bytes"])
        summary_bytes = None
        if summaries:
            with archive.open(summaries[0]) as stream:
                summary_bytes = _read_limited(stream, limits["max_text_bytes"])
        return data_bytes, summary_bytes, data.filename


def _directory_texts(path, limits):
    matches = []
    count = 0
    for root, dirs, names in os.walk(path, followlinks=False):
        dirs[:] = sorted(d for d in dirs if not Path(root, d).is_symlink())
        count += len(dirs) + len(names)
        if count > limits["max_members"]:
            raise ReportError("Слишком много элементов в каталоге отчёта")
        if "fastqc_data.txt" in names:
            matches.append(Path(root, "fastqc_data.txt"))
    if len(matches) != 1:
        raise ReportError("Каталог должен содержать ровно один fastqc_data.txt")
    data = matches[0]
    summary = data.with_name("summary.txt")
    if data.is_symlink() or summary.is_symlink():
        raise ReportError("Файлы данных отчёта не должны быть символическими ссылками")
    with data.open("rb") as stream:
        data_bytes = _read_limited(stream, limits["max_text_bytes"])
    summary_bytes = None
    if summary.exists():
        with summary.open("rb") as stream:
            summary_bytes = _read_limited(stream, limits["max_text_bytes"])
    return data_bytes, summary_bytes, data.relative_to(path).as_posix()


def parse_report(path, config=None):
    config = config or load_config()
    limits = config["limits"]
    path = Path(path)
    try:
        if not path.exists():
            raise ArgumentError(f"Отчёт не найден: {path}")
        if path.is_dir():
            data, summary_data, member = _directory_texts(path, limits)
            artifact_path = path / member
        elif path.suffix.lower() == '.txt':
            with path.open('rb') as stream:
                data = _read_limited(stream, limits['max_text_bytes'])
            summary_data, member, artifact_path = None, None, path
        else:
            data, summary_data, member = _zip_texts(path, limits)
            artifact_path = path
        artifact_digest = hashlib.sha256()
        with artifact_path.open('rb') as stream:
            for block in iter(lambda: stream.read(1024 * 1024), b''):
                artifact_digest.update(block)
        text = data.decode("utf-8-sig")
        summary_text = summary_data.decode("utf-8-sig") if summary_data is not None else None
    except ReportError:
        raise
    except (OSError, ValueError, UnicodeError, RuntimeError, EOFError, zlib.error, zipfile.BadZipFile, NotImplementedError) as error:
        raise ReportError(f"Не удалось прочитать FastQC {path}: {error}") from error
    lines = text.splitlines()
    if not lines or not re.fullmatch(r"##FastQC\s+\S+", lines[0]):
        raise ReportError("Отсутствует заголовок ##FastQC с версией")
    version = lines[0].split()[1]
    modules, issues = {}, []
    current = None
    row_count = 0
    for number, line in enumerate(lines[1:], 2):
        if len(line) > limits["max_line_chars"]:
            raise ReportError("Слишком длинная строка отчёта")
        if not line.strip():
            continue
        if line == ">>END_MODULE":
            if current is None:
                raise ReportError(f"Лишний END_MODULE в строке {number}")
            current = None
        elif line.startswith(">>"):
            if current is not None:
                current.complete = False
                issues.append(f"Незавершённый модуль: {current.name}")
            parts = line[2:].split("\t")
            if len(parts) != 2 or parts[1].lower() not in ("pass", "warn", "fail"):
                raise ReportError(f"Некорректный заголовок модуля в строке {number}")
            name, status = parts[0], parts[1].lower()
            if name in modules:
                raise ReportError(f"Повторяющийся модуль: {name}")
            current = Module(name, status)
            modules[name] = current
        elif current is None:
            raise ReportError(f"Данные вне модуля в строке {number}")
        elif line.startswith("#"):
            columns = line[1:].rstrip("\t").split("\t")
            if columns[0].startswith("Total ") and len(columns) == 2:
                current.annotations[columns[0]] = columns[1]
            elif not current.rows:
                current.columns = columns
                if len(set(columns)) != len(columns):
                    current.complete = False
                    issues.append(f"Повторяющиеся столбцы: {current.name}")
            else:
                issues.append(f"Неожиданный заголовок в {current.name}")
                current.complete = False
        else:
            row_count += 1
            if row_count > limits["max_rows"]:
                raise ReportError("Превышено допустимое число строк таблиц")
            row = line.split("\t")
            while len(row) > len(current.columns) and row[-1] == "":
                row.pop()
            if not current.columns or len(row) != len(current.columns):
                current.complete = False
                issues.append(f"Некорректное число столбцов: {current.name}, строка {number}")
            else:
                current.rows.append(row)
    if current is not None:
        current.complete = False
        issues.append(f"Незавершённый модуль: {current.name}")
    if not modules:
        raise ReportError("В отчёте нет модулей FastQC")
    basic = modules.get("Basic Statistics")
    filename = None
    if basic and basic.complete:
        filenames = [r[1] for r in basic.rows if len(r) == 2 and r[0] == "Filename"]
        if len(filenames) > 1:
            raise ReportError("Неоднозначный Filename в Basic Statistics")
        filename = filenames[0] if filenames else None
    summary = {}
    if summary_text is None:
        issues.append("Отсутствует summary.txt; использованы статусы из fastqc_data.txt")
    else:
        summary_names = set()
        for line in summary_text.splitlines():
            if not line.strip():
                continue
            parts = line.split("\t")
            if len(parts) != 3 or parts[0].lower() not in ("pass", "warn", "fail") or parts[1] in summary:
                raise ReportError("Некорректный summary.txt")
            status, name, original = parts
            summary_names.add(original)
            summary[name] = status.lower()
            if name in modules and modules[name].status != status.lower():
                issues.append(f"Статус {name} различается в summary.txt и fastqc_data.txt")
            if name not in modules:
                issues.append(f"Модуль {name} есть в summary.txt, но отсутствует в данных")
        if len(summary_names) > 1 or (filename and summary_names and summary_names != {filename}):
            raise ReportError("summary.txt и fastqc_data.txt относятся к разным исходным файлам")
    digest = hashlib.sha256(data + b"\0" + (summary_data or b"")).hexdigest()
    return Report(str(path.resolve()), digest, version, filename, modules, summary, list(dict.fromkeys(issues)),
                  artifact_digest.hexdigest(), member)
