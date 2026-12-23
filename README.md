# Поиск малых вариантов в геноме HG001

Курсовая работа · Леваньков Иван Александрович · Illumina, GRCh38.p14

**[Основной проект · SeqMap → Strelka2](CourseWork/SeqMap/)** &nbsp; · &nbsp; **[Скачать отчёт и таблицы одним ZIP](CourseWork/SeqMap/HG001-review.zip?raw=1)** &nbsp; · &nbsp; [PDF](CourseWork/SeqMap/HG001-SeqMap-Strelka2.pdf) &nbsp; · &nbsp; [DOCX](CourseWork/SeqMap/HG001-SeqMap-Strelka2.docx)

Какая часть найденных вариантов подтверждается эталоном и сколько известных изменений удаётся обнаружить? В доверенных областях Genome in a Bottle (GIAB) подтвердились **98,56 %** вызовов Strelka2 со статусом PASS. Они охватили **23,04 %** эталонных вариантов. Главная потеря — вставки и делеции. Даже при снятии фильтра PASS совпали только 106 из 466 616 эталонных инделов.

[![Схема основного исследования HG001. Из 30 пар файлов в анализ вошли 27. Один VCF оценён с фильтром PASS и без него.](CourseWork/SeqMap/Report/workflow.svg)](CourseWork/SeqMap/)

## Как проверить работу

**Без Git и установки биоинформатических программ.** [Скачайте архив для проверки](CourseWork/SeqMap/HG001-review.zip?raw=1), распакуйте и откройте `HG001/report.html` в браузере. Архив весит около 150 КБ. Чтобы пересчитать показатели, из папки `HG001` выполните `python3 Evidence/check.py` или `py Evidence/check.py` в Windows.

| Что посмотреть | С чего начать |
| --- | --- |
| Как отбор PASS меняет точность, полноту и F1 | [Скачайте HTML](CourseWork/SeqMap/report.html?raw=1) и откройте в браузере. Выберите класс вариантов, библиотеку или одну из 27 пар. График покрытия позволяет менять порог глубины. Всё работает без сети. |
| Какие данные вошли в анализ | [Список исходных FASTQ с адресами NCBI и SHA-256](CourseWork/SeqMap/Inputs/fastq.tsv) · [Три исключённые пары](CourseWork/SeqMap/Evidence/excluded.tsv) |
| Почему не обрезали прочтения и как проверяли BAM | [Обоснование решений](CourseWork/SeqMap/) · [Промежуточные результаты](CourseWork/SeqMap/Evidence/) · [Скачать MultiQC](CourseWork/SeqMap/multiqc_report.html?raw=1) |
| Как посчитаны совпадения и пропуски | [Исходные числа](CourseWork/SeqMap/Evidence/comparison.tsv) · [Как повторить сравнение с GIAB](CourseWork/SeqMap/Benchmark/) |

**Из репозитория.** Команда ниже проверит таблицы, контрольные суммы индексов и MultiQC, интерактивный отчёт и содержимое ZIP. Достаточно Python 3.8+ без дополнительных пакетов. Из корня репозитория выполните команду без загрузки FASTQ, BAM и VCF.

```bash
python3 CourseWork/SeqMap/Report/build.py --check
```

<details>
<summary>Как получить только основной проект без крупных файлов Git LFS</summary>

В Linux или WSL понадобится Git с поддержкой разреженного клонирования.

```bash
GIT_LFS_SKIP_SMUDGE=1 git clone --depth 1 --filter=blob:none --sparse https://github.com/les0pilka/NGS.git NGS-HG001
cd NGS-HG001
GIT_LFS_SKIP_SMUDGE=1 git sparse-checkout set CourseWork/SeqMap
python3 CourseWork/SeqMap/Report/build.py --check
```

Для независимой проверки VCF доступны [ссылка на сам файл и отдельная команда](CourseWork/SeqMap/Benchmark/). Полный BAM в публичном выпуске сейчас недоступен.

</details>

## Анализ HG001 на GRCh38.p14

| Картирование → поиск вариантов | Пар FASTQ | Полный цикл | Картировано | Глубина Qualimap | F1 GIAB | Отчёт |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| **[SeqMap → Strelka2](CourseWork/SeqMap/)** | **27** | **—** | **80,81 %** | **7,16×** | **66,11 %** | **[PDF](CourseWork/SeqMap/HG001-SeqMap-Strelka2.pdf) · [DOCX](CourseWork/SeqMap/HG001-SeqMap-Strelka2.docx)** |
| [MapMe 0.2.19 → FreeBayes](CourseWork/MapMe/) | 30 | 6:45:56 | 94,86 % | 9,43× | 92,11 % | [PDF](CourseWork/MapMe/HG001-MapMe-FreeBayes.pdf) · [DOCX](CourseWork/MapMe/HG001-MapMe-FreeBayes.docx) |
| [MapMe 0.2.18 → FreeBayes](CourseWork/old/MapMe/) | 30 | 6:45:00 | 94,86 % | 9,43× | 92,11 % | [PDF](CourseWork/old/MapMe/HG001-MapMe-FreeBayes.pdf) · [DOCX](CourseWork/old/MapMe/HG001-MapMe-FreeBayes.docx) |
| [HISAT2 → FreeBayes](CourseWork/Hisat2/) | 30 | 7:00:38 | 94,50 % | 9,38× | 90,91 % | [PDF](CourseWork/Hisat2/HG001-HISAT2-FreeBayes.pdf) · [DOCX](CourseWork/Hisat2/HG001-HISAT2-FreeBayes.docx) |
| [GEM3 → FreeBayes](CourseWork/GEM3/) | 30 | 8:56:39 | 98,65 % | 9,73× | 90,71 % | [PDF](CourseWork/GEM3/HG001-GEM3-FreeBayes.pdf) · [DOCX](CourseWork/GEM3/HG001-GEM3-FreeBayes.docx) |
| [BWA → FreeBayes](CourseWork/BWA/) | 30 | 21:02:00 | 96,83 % | 9,58× | 90,15 % | [PDF](CourseWork/BWA/HG001-BWA-FreeBayes.pdf) · [DOCX](CourseWork/BWA/HG001-BWA-FreeBayes.docx) |

В первой строке F1 рассчитан для всех статусов FILTER в пределах области оценки. При отборе только PASS он равен **37,35 %**. Для SeqMap известна длительность картирования и подготовки парных BAM (261 ч 54 мин). Время полного цикла не зафиксировано.

Общая таблица показывает результаты шести цепочек анализа. В основном проекте обработаны 27 пар файлов, в остальных — 30. Также различаются программы поиска вариантов. По разнице F1 нельзя изолировать влияние картировщика.

### Сравнение пяти полных циклов с FreeBayes

[Сравнение двух версий MapMe, HISAT2, GEM3 и BWA](CourseWork/) · [PDF](CourseWork/HG001-MapMe-HISAT2-GEM3-BWA.pdf) · [DOCX](CourseWork/HG001-MapMe-HISAT2-GEM3-BWA.docx) · [Данные пяти запусков (CSV)](CourseWork/Comparison/summary.csv)

Во всех пяти запусках обработали одни и те же 30 пар файлов FASTQ. Варианты определяли с помощью FreeBayes 1.3.10. Для BWA использовали команды `aln` и `sampe`. Длительность рассчитали по меткам UTC.

Время от начала индексации до готового BAM у MapMe 0.2.19 составило 3 ч 07 мин 22 с. Это на 15 мин 25 с меньше, чем у MapMe 0.2.18. Весь цикл занял 6 ч 45 мин 56 с. Обе версии дали F1 92,11 % при оценке малых вариантов на эталонных участках GIAB.

- [Архив предыдущего сравнения и отчёта MapMe 0.2.18](CourseWork/old/)

## Программы и презентации

[NGSMe 0.6.9](Soft/NGSMe/) включает [MapMe 0.2.20](Soft/NGSMe/third_party/mapme/) для Linux и WSL. В разделе [Soft](Soft/) доступны [дистрибутив NGSMe](Soft/NGSMe-0.6.9.zip), [отдельный архив MapMe](Soft/mapme-0.2.20-linux-x86_64.tar.gz), контрольные суммы, инструкции и [презентации](Soft/Presentations/).
