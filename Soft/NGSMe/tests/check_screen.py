"""Check the terminal cells painted by NGSMe; requires only Python's stdlib."""
import pathlib
import re
import sys

screen = [[" "] * 78 for _ in range(24)]
row = col = 0
text = pathlib.Path(sys.argv[1]).read_text(encoding="utf-8")
tokens = re.split(r"(\x1b\[[0-9;?]*[A-Za-z])", text)
for token in tokens:
    if token.startswith("\x1b["):
        if token.endswith("H"):
            coords = token[2:-1].split(";")
            row = int(coords[0] or 1) - 1
            col = int(coords[1] if len(coords) > 1 else 1) - 1
        elif token == "\x1b[2J":
            screen = [[" "] * 78 for _ in range(24)]
        continue
    for char in token:
        if char == "\n":
            row += 1
            col = 0
        else:
            assert 0 <= row < 24 and 0 <= col < 78, (row, col, char)
            screen[row][col] = char
            col += 1

lines = ["".join(line) for line in screen]
assert "NGSMe" in lines[1]
assert "NN   NN" in lines[3] and "eeeee" in lines[7]
if len(sys.argv) > 2 and sys.argv[2] == "project":
    assert "ПРОЕКТ: Test project" in lines[9]
    assert "[1] Загрузить данные по идентификатору" in lines[11]
    assert "[2] Оценка качества" in lines[12]
    assert "[3] Триммирование" in lines[13]
    assert "[4] Выбор целевых файлов" in lines[14]
    assert "[5] FastQC Analyzer" in lines[15]
    assert "[6] Полный цикл" in lines[16]
    assert "[7] Сравнение" in lines[17]
    assert "[8] Картирование" in lines[18]
    assert "[9] Variant Calling" in lines[19]
    assert "[0] Назад" in lines[21]
elif len(sys.argv) > 2 and sys.argv[2] == "selection":
    assert "ВЫБОР ЦЕЛЕВЫХ ФАЙЛОВ" in lines[9]
    assert "[1]" in lines[11]
    assert "[0] Применить" in lines[18]
elif len(sys.argv) > 2 and sys.argv[2] == "trimming":
    assert "ТРИММИРОВАНИЕ" in lines[9]
    assert "[1] fastp" in lines[12]
    assert "[2] Trimmomatic" in lines[13]
    assert "[3] Trim Galore" in lines[14]
    assert "[4] Cutadapt" in lines[15]
    assert "[5] BBDuk" in lines[16]
    assert "[6] sickle-trim" in lines[17]
elif len(sys.argv) > 2 and sys.argv[2] == "installation":
    assert "SRA Toolkit" in lines[10]
    assert "FastQC" in lines[11]
    assert "Trimmomatic" in lines[12]
    assert "fastp" in lines[13]
    assert "Python + FastQC Analyzer" in lines[14]
    assert "Trim Galore" in lines[15]
    assert "Cutadapt" in lines[16]
    assert "BBDuk" in lines[17]
    assert "sickle-trim" in lines[18]
else:
    assert "[1] Установка софта" in lines[17]
    assert "[2] Новый проект" in lines[18]
    assert "[3] Мои проекты" in lines[19]
    assert "[0] Выход" in lines[21]
    assert "Введите цифру" in lines[22]
for index, line in enumerate(lines):
    edge = "+" if index in (0, 8, 20, 23) else "|"
    assert line[0] == edge and line[-1] == edge, (index, line)
