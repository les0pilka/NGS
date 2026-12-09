# FastQC Analyzer 0.1.0 — сборка ngsme-0.4.5

Самостоятельный Python CLI для детерминированной интерпретации FastQC.
Требуется Python 3.9+; runtime-зависимости — стандартная библиотека.
Пакет содержит независимые fastqc_analyzer и ngsme_history, две точки входа
fastqc-analyzer и ngsme-history. NGSMe остаётся Bash-оркестратором.

В сборке `ngsme-0.5.3-post3` сумма целочисленных отсчётов в гистограмме
длин должна совпадать с Total Sequences. Занятые интервалы сверяются с
зарегистрированной минимальной и максимальной длиной. При противоречии
исходная таблица сохраняется в `extensions.ngsme.raw_modules`, модуль
получает статус `invalid`. Поддержка плохого хвоста количеством прочтений
остаётся неизвестной. Именованные метрики Q20 и Q30 используют Q20 и Q30
при любом пользовательском пороге экспертного правила.
Взвешенные средние качества и GC используют `math.fsum` для устойчивого
сложения чисел с плавающей точкой. На отчётах HG001 численные результаты
сверены между Python 3.11 и 3.12.

В сборке 0.4.5 планы вариантов поддерживают шесть программ: `fastp`, `trimmomatic`, `trim-galore`, `cutadapt`, `bbduk`, `sickle-trim`. [Профили, ограничения адаптеров и установка](release-0.4.5.md). Формат плана — 1.1.0; старый план необходимо сформировать повторно по исходным ZIP.

- [Документация 0.4.4: установка, CLI, JSON, правила, графики, ограничения](fastqc-analyzer-0.4.4.md)
- [История, writer, восстановление и Markdown-потребитель](history.md)
- [Архив документации 0.4.3 и старого JSON](fastqc-analyzer-legacy.md)
- [Исходные требования 0.4.4](specs/0.4.4/00_START_HERE.md)

```bash
python -m pip install --no-index --no-deps --force-reinstall fastqc_analyzer-0.1.0-py3-none-any.whl
python -m fastqc_analyzer analyze --r1 sample_fastqc.zip --mode se \
  --output analysis.json --text-output analysis.txt --figures-dir figures \
  --detail full --color auto --education suggest
python -m ngsme_history --help
```

В NGSMe перенесите весь релиз с wheels/ и выполните «Установка софта».
Обновится выделенное окружение; системный Python и Conda base не меняются.
Новый JSON содержит result_type=fastqc.analysis. Для старых потребителей есть
--legacy-json; один номер schema_version не различает старый и новый контракты.
