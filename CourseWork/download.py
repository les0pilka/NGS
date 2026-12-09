"""Скачать итоговые файлы курса из GitHub Releases. Нужен Python 3.8+."""

import argparse
from contextlib import contextmanager
import hashlib
import http.client
import json
import os
from pathlib import Path
import re
import stat
import sys
from urllib.request import urlopen


RELEASES = "https://github.com/les0pilka/NGS/releases/download/"
PROJECTS = ("SeqMap", "Hisat2")
FILES = {"bam": "HG001.bam", "vcf": "HG001.variants.vcf.gz"}
BLOCK = 2 ** 20


def blocks(stream, size):
    """Читает ровно size байт с ограниченной памятью."""
    while size:
        block = stream.read(min(BLOCK, size))
        if not block:
            raise ValueError("Преждевременный конец данных")
        yield block
        size -= len(block)


def check_hash(value):
    return isinstance(value, str) and re.fullmatch(r"[0-9a-f]{64}", value)


def framing(item):
    """ZIP Store из одного файла состоит из заголовка, исходных байтов и каталога."""
    if "archive" not in item:
        return b"", b""
    arc = item["archive"]
    if item["name"] != FILES["bam"] or arc["format"] != "zip-store" or not check_hash(arc["sha256"]):
        raise ValueError("Неизвестный формат архива или некорректный SHA-256")
    head = bytes.fromhex(arc["header_hex"])
    tail = bytes.fromhex(arc["trailer_hex"])
    if (not head or not tail or type(arc["size"]) is not int
            or arc["size"] != len(head) + item["size"] + len(tail)):
        raise ValueError("Несогласованные границы ZIP в манифесте")
    return head, tail


def load_manifest(folder, project):
    data = json.loads((folder / "manifest.json").read_text(encoding="utf-8-sig"))
    tag = data["tag"]
    if not isinstance(tag, str) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]*", tag):
        raise ValueError("Некорректный тег релиза в manifest.json")
    entries = {}
    for item in data["files"]:
        name = item["name"]
        if name not in FILES.values() or name in entries or item["project"] != project:
            raise ValueError(f"Неожиданная запись файла: {name}")
        size = item["size"]
        if type(size) is not int or size <= 0 or not check_hash(item["sha256"]):
            raise ValueError(f"Некорректный размер или SHA-256 файла {name}")
        head, tail = framing(item)
        offset = 0
        assets = item["assets"]
        for index, asset in enumerate(assets, 1):
            full_name = f"{project}.{name}"
            if "archive" in item:
                allowed = (f"{full_name}.zip.{index:03d}",)
            else:
                part_name = f"{full_name}.part{index:03d}"
                allowed = (part_name, full_name) if len(assets) == 1 else (part_name,)
            if (asset["name"] not in allowed or type(asset["offset"]) is not int
                    or asset["offset"] != offset or type(asset["size"]) is not int
                    or asset["size"] <= 0 or not check_hash(asset["sha256"])):
                raise ValueError(f"Ошибка имени, размера, хеша или смещения части {index} файла {name}")
            offset += asset["size"]
        if offset != len(head) + size + len(tail):
            raise ValueError(f"Сумма размеров частей {name} не совпадает с размером файла")
        entries[name] = item
    if set(entries) != set(FILES.values()):
        raise ValueError("В манифесте должны быть BAM и VCF выбранного проекта")
    return tag, entries


def open_workfile(path):
    # Существующий временный файл может принадлежать прерванной передаче.
    if path.is_symlink():
        raise ValueError(f"Символическая ссылка вместо рабочего файла: {path}")
    flags = os.O_RDWR | os.O_CREAT | getattr(os, "O_BINARY", 0) | getattr(os, "O_NOFOLLOW", 0)
    handle = os.fdopen(os.open(path, flags, 0o600), "r+b")
    info = os.fstat(handle.fileno())
    if not stat.S_ISREG(info.st_mode) or info.st_nlink > 1:
        handle.close()
        raise ValueError(f"Нужен обычный рабочий файл без дополнительных ссылок: {path}")
    return handle


@contextmanager
def project_lock(folder):
    # ОС освобождает блокировку при закрытии программы, даже после прерывания.
    with open_workfile(folder / ".download.lock") as lock:
        if os.fstat(lock.fileno()).st_size == 0:
            lock.write(b"0")
            lock.flush()
        lock.seek(0)
        try:
            if os.name == "nt":
                import msvcrt
                msvcrt.locking(lock.fileno(), msvcrt.LK_NBLCK, 1)
            else:
                import fcntl
                fcntl.flock(lock.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError as error:
            raise ValueError("Не удалось заблокировать каталог. Проверьте, нет ли другой загрузки.") from error
        yield


def part_layout(asset, head, size, tail):
    """Выделяет в транспортном томе заголовок, диапазон BAM и окончание ZIP."""
    left = asset["offset"]
    right = left + asset["size"]
    file_start = len(head)
    file_end = file_start + size
    start = min(size, max(0, left - file_start))
    end = min(size, max(0, right - file_start))
    return head[left:right], start, end, tail[max(0, left-file_end):max(0, right-file_end)]


def part_matches(stream, layout, expected):
    head, start, end, tail = layout
    stream.seek(start)
    checksum = hashlib.sha256(head)
    for block in blocks(stream, end-start):
        checksum.update(block)
    checksum.update(tail)
    return checksum.hexdigest() == expected


def file_matches(stream, item, head, tail):
    stream.seek(0)
    original = hashlib.sha256()
    archive = hashlib.sha256(head) if "archive" in item else None
    for block in blocks(stream, item["size"]):
        original.update(block)
        if archive is not None:
            archive.update(block)
    if original.hexdigest() != item["sha256"]:
        return False
    if archive is not None:
        archive.update(tail)
        if archive.hexdigest() != item["archive"]["sha256"]:
            raise ValueError("SHA-256 полного ZIP не совпадает с манифестом")
    return True


def append_asset(stream, asset, layout, url, opener):
    head, start, end, tail = layout
    checksum = hashlib.sha256()
    stream.seek(start)
    try:
        with opener(url, timeout=90) as response:
            if response.status != 200:
                raise ValueError(f"Неожиданный HTTP-статус {response.status}")
            if b"".join(blocks(response, len(head))) != head:
                raise ValueError(f"Неверный заголовок ZIP в {asset['name']}")
            checksum.update(head)
            for block in blocks(response, end-start):
                stream.write(block)
                checksum.update(block)
            if b"".join(blocks(response, len(tail))) != tail:
                raise ValueError(f"Неверное окончание ZIP в {asset['name']}")
            checksum.update(tail)
            if response.read(1) or checksum.hexdigest() != asset["sha256"]:
                raise ValueError(f"Размер или SHA-256 части {asset['name']} не совпадает")
        stream.flush()
    except BaseException:
        stream.truncate(start)
        raise


def fetch(folder, tag, item, opener=urlopen):
    head, tail = framing(item)
    target = folder / item["name"]
    partial = target.with_name(target.name + ".partial")
    if target.is_symlink():
        raise ValueError(f"Символическая ссылка вместо результата: {target}")
    if target.exists():
        if target.is_file() and target.stat().st_size == item["size"]:
            with target.open("rb") as existing:
                if file_matches(existing, item, head, tail):
                    if partial.exists() and not partial.is_symlink() and partial.samefile(target):
                        partial.unlink()
                    print(f"Уже проверен: {target.name}")
                    return
        raise FileExistsError(f"Существующий файл отличается от ожидаемого: {target}")

    with open_workfile(partial) as stream:
        have = os.fstat(stream.fileno()).st_size
        for asset in item["assets"]:
            layout = part_layout(asset, head, item["size"], tail)
            start, end = layout[1:3]
            if end <= have:
                if part_matches(stream, layout, asset["sha256"]):
                    print(f"Проверена ранее загруженная часть: {asset['name']}", flush=True)
                    continue
            # Отбрасываем повреждённую или незавершённую часть и весь остаток.
            stream.truncate(start)
            have = start
            print(f"Загрузка {asset['name']} ({asset['size']:,} байт)", flush=True)
            append_asset(stream, asset, layout, RELEASES + tag + "/" + asset["name"], opener)
        stream.truncate(item["size"])
        stream.flush()
        os.fsync(stream.fileno())
        if not file_matches(stream, item, head, tail):
            raise ValueError(f"SHA-256 собранного файла {target.name} не совпадает")

    # Эти операции атомарно отказывают при появлении чужого конечного файла.
    if os.name == "nt":
        os.rename(partial, target)
    else:
        os.link(partial, target)
        partial.unlink()
    print(f"Готово: {target.name}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project", choices=PROJECTS)
    parser.add_argument("--only", choices=FILES, help="скачать только BAM или VCF")
    args = parser.parse_args()
    folder = Path(__file__).resolve().parent / args.project
    try:
        tag, entries = load_manifest(folder, args.project)
        with project_lock(folder):
            for kind in ([args.only] if args.only else FILES):
                fetch(folder, tag, entries[FILES[kind]])
    except KeyboardInterrupt:
        print("Загрузка остановлена. Для продолжения повторите команду.", file=sys.stderr)
        return 130
    except (OSError, ValueError, KeyError, TypeError, http.client.HTTPException) as error:
        print(f"Ошибка: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
