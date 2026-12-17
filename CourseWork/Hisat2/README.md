# HG001 · HISAT2 / FreeBayes

NGSMe 0.6.9 обработал все 30 пар файлов FASTQ образца HG001 на GRCh38.p14. В проекте **CursH2** (17.12.2026) первично картировано 209 311 511 из 221 482 478 прочтений (94,50 %). В VCF FreeBayes 5 482 780 строк, из них 4 584 221 содержат нереференсный генотип. Во всех строках указано `FILTER=.`.

| Материал | Скачать |
| --- | --- |
| Курсовой отчёт | [PDF](HG001-HISAT2-FreeBayes.pdf) · [DOCX](HG001-HISAT2-FreeBayes.docx) |
| MultiQC | [Скачать HTML](multiqc_report.html?raw=1) и открыть в браузере |
| Qualimap 2.3 | [Результаты BAM QC](Qualimap/genome_results.txt) · [Пороги покрытия](Qualimap/genome_fraction_coverage.txt) · [MAPQ по окнам](Qualimap/mapping_quality_across_reference.txt) |

Рисунки построены по графикам и таблицам расширенной сводки MultiQC 1.35 для CursH2. В неё вошли исходные результаты FastQC и Qualimap, статистика Picard по трём библиотекам, данные о первичных выравниваниях, типах записей и генотипах. Для сводки дополнительно рассчитаны SAMtools idxstats и coverage по готовому BAM и BCFtools stats по готовому VCF.

## Qualimap

Средняя глубина по всем 705 последовательностям составила **9,38×**. В BAM отмечено 904 676 дубликатов. Показатель 100 % в Qualimap относится к уже отобранным картированным записям. Доля от всех исходных прочтений составила **94,50 %**.

| ≥ 1× | ≥ 5× | ≥ 10× | ≥ 20× | ≥ 30× |
| ---: | ---: | ---: | ---: | ---: |
| 92,96 % | 83,84 % | 47,84 % | 1,64 % | 0,29 % |

## Сравнение с GIAB HG001 v4.2.1

В эталонных участках хромосом 1–22 точность составила **92,87 %**, полнота — **89,02 %**, F1 — **90,91 %**. Оценка относится ко всей цепочке HISAT2 и FreeBayes. Условия сравнения и подсчёт совпадений с помощью RTG vcfeval приведены на страницах 15–16.

Идентификатор запуска NGSMe — `fdcf806e-63f8-4a1b-a952-6b730916f947`. Исходные BAM и VCF этого запуска хранятся в проекте CursH2.

| Исходный файл CursH2 | SHA-256 |
| --- | --- |
| `final.bam` | `7ed2638355959c93e8a55a90c1444724b62845dc5a7e838e2c4d2d2c3bfb8787` |
| `final.bam.bai` | `cef60cfee7a2657e753fdb7763c05c6ddf6159439afd28119d7a2f75f3b86be5` |
| `variants.vcf` | `05172f0bc288c71970c34a0e789c46370617167b576e3fd2b4dd890c6d0e5a9a` |

## Архив предыдущего анализа HISAT2

Файлы BAM, VCF и их индексы, манифест и команды загрузки ниже относятся к выпуску `coursework-hg001-v1`. В старом VCF 5 482 789 записей, в CursH2 — 5 482 780. Для проверки нового отчёта используйте материалы CursH2 выше.

| Материал предыдущего анализа | Скачать |
| --- | --- |
| MultiQC | [Исходная сводка HTML](https://github.com/les0pilka/NGS/raw/4aab26c64cfe4175d2b2d880f6b92ab79512f187/CourseWork/Hisat2/multiqc_report.html) |
| Итоговый VCF | [HG001.variants.vcf.gz](HG001.variants.vcf.gz) · [Скачать из релиза](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/Hisat2.HG001.variants.vcf.gz) · [Индекс TBI](HG001.variants.vcf.gz.tbi) |
| Итоговый BAM | [Архив из 51 томов](#тома-архива-bam) · [Индекс BAI](HG001.bam.bai) |

## Получить BAM предыдущего анализа

Из корня клонированного репозитория выполните команду. Загрузчик сохранит BAM в каталоге проекта и проверит его целостность после скачивания.

```sh
python CourseWork/download.py Hisat2 --only bam
```

Размер исходного BAM — 27 080 551 348 байт. Размер VCF.gz — 376 964 021 байт. SHA-256 исходных файлов и каждого тома собраны в [манифесте](manifest.json).

## Тома архива BAM

Скачайте все тома в один каталог и откройте первый файл с расширением .001 в 7-Zip. Внутри находится HG001.bam. В Linux тома можно соединить и извлечь через unzip. Для этого способа требуется место и для архива, и для извлечённого BAM.

```sh
cat Hisat2.HG001.bam.zip.[0-9][0-9][0-9] > HG001.bam.zip
unzip HG001.bam.zip
```

| Том | Скачать | Размер, байт |
| --- | --- | ---: |
| 001 | [Hisat2.HG001.bam.zip.001](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/Hisat2.HG001.bam.zip.001) | 536 870 912 |
| 002 | [Hisat2.HG001.bam.zip.002](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/Hisat2.HG001.bam.zip.002) | 536 870 912 |
| 003 | [Hisat2.HG001.bam.zip.003](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/Hisat2.HG001.bam.zip.003) | 536 870 912 |
| 004 | [Hisat2.HG001.bam.zip.004](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/Hisat2.HG001.bam.zip.004) | 536 870 912 |
| 005 | [Hisat2.HG001.bam.zip.005](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/Hisat2.HG001.bam.zip.005) | 536 870 912 |
| 006 | [Hisat2.HG001.bam.zip.006](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/Hisat2.HG001.bam.zip.006) | 536 870 912 |
| 007 | [Hisat2.HG001.bam.zip.007](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/Hisat2.HG001.bam.zip.007) | 536 870 912 |
| 008 | [Hisat2.HG001.bam.zip.008](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/Hisat2.HG001.bam.zip.008) | 536 870 912 |
| 009 | [Hisat2.HG001.bam.zip.009](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/Hisat2.HG001.bam.zip.009) | 536 870 912 |
| 010 | [Hisat2.HG001.bam.zip.010](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/Hisat2.HG001.bam.zip.010) | 536 870 912 |
| 011 | [Hisat2.HG001.bam.zip.011](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/Hisat2.HG001.bam.zip.011) | 536 870 912 |
| 012 | [Hisat2.HG001.bam.zip.012](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/Hisat2.HG001.bam.zip.012) | 536 870 912 |
| 013 | [Hisat2.HG001.bam.zip.013](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/Hisat2.HG001.bam.zip.013) | 536 870 912 |
| 014 | [Hisat2.HG001.bam.zip.014](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/Hisat2.HG001.bam.zip.014) | 536 870 912 |
| 015 | [Hisat2.HG001.bam.zip.015](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/Hisat2.HG001.bam.zip.015) | 536 870 912 |
| 016 | [Hisat2.HG001.bam.zip.016](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/Hisat2.HG001.bam.zip.016) | 536 870 912 |
| 017 | [Hisat2.HG001.bam.zip.017](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/Hisat2.HG001.bam.zip.017) | 536 870 912 |
| 018 | [Hisat2.HG001.bam.zip.018](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/Hisat2.HG001.bam.zip.018) | 536 870 912 |
| 019 | [Hisat2.HG001.bam.zip.019](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/Hisat2.HG001.bam.zip.019) | 536 870 912 |
| 020 | [Hisat2.HG001.bam.zip.020](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/Hisat2.HG001.bam.zip.020) | 536 870 912 |
| 021 | [Hisat2.HG001.bam.zip.021](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/Hisat2.HG001.bam.zip.021) | 536 870 912 |
| 022 | [Hisat2.HG001.bam.zip.022](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/Hisat2.HG001.bam.zip.022) | 536 870 912 |
| 023 | [Hisat2.HG001.bam.zip.023](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/Hisat2.HG001.bam.zip.023) | 536 870 912 |
| 024 | [Hisat2.HG001.bam.zip.024](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/Hisat2.HG001.bam.zip.024) | 536 870 912 |
| 025 | [Hisat2.HG001.bam.zip.025](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/Hisat2.HG001.bam.zip.025) | 536 870 912 |
| 026 | [Hisat2.HG001.bam.zip.026](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/Hisat2.HG001.bam.zip.026) | 536 870 912 |
| 027 | [Hisat2.HG001.bam.zip.027](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/Hisat2.HG001.bam.zip.027) | 536 870 912 |
| 028 | [Hisat2.HG001.bam.zip.028](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/Hisat2.HG001.bam.zip.028) | 536 870 912 |
| 029 | [Hisat2.HG001.bam.zip.029](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/Hisat2.HG001.bam.zip.029) | 536 870 912 |
| 030 | [Hisat2.HG001.bam.zip.030](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/Hisat2.HG001.bam.zip.030) | 536 870 912 |
| 031 | [Hisat2.HG001.bam.zip.031](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/Hisat2.HG001.bam.zip.031) | 536 870 912 |
| 032 | [Hisat2.HG001.bam.zip.032](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/Hisat2.HG001.bam.zip.032) | 536 870 912 |
| 033 | [Hisat2.HG001.bam.zip.033](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/Hisat2.HG001.bam.zip.033) | 536 870 912 |
| 034 | [Hisat2.HG001.bam.zip.034](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/Hisat2.HG001.bam.zip.034) | 536 870 912 |
| 035 | [Hisat2.HG001.bam.zip.035](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/Hisat2.HG001.bam.zip.035) | 536 870 912 |
| 036 | [Hisat2.HG001.bam.zip.036](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/Hisat2.HG001.bam.zip.036) | 536 870 912 |
| 037 | [Hisat2.HG001.bam.zip.037](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/Hisat2.HG001.bam.zip.037) | 536 870 912 |
| 038 | [Hisat2.HG001.bam.zip.038](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/Hisat2.HG001.bam.zip.038) | 536 870 912 |
| 039 | [Hisat2.HG001.bam.zip.039](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/Hisat2.HG001.bam.zip.039) | 536 870 912 |
| 040 | [Hisat2.HG001.bam.zip.040](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/Hisat2.HG001.bam.zip.040) | 536 870 912 |
| 041 | [Hisat2.HG001.bam.zip.041](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/Hisat2.HG001.bam.zip.041) | 536 870 912 |
| 042 | [Hisat2.HG001.bam.zip.042](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/Hisat2.HG001.bam.zip.042) | 536 870 912 |
| 043 | [Hisat2.HG001.bam.zip.043](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/Hisat2.HG001.bam.zip.043) | 536 870 912 |
| 044 | [Hisat2.HG001.bam.zip.044](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/Hisat2.HG001.bam.zip.044) | 536 870 912 |
| 045 | [Hisat2.HG001.bam.zip.045](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/Hisat2.HG001.bam.zip.045) | 536 870 912 |
| 046 | [Hisat2.HG001.bam.zip.046](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/Hisat2.HG001.bam.zip.046) | 536 870 912 |
| 047 | [Hisat2.HG001.bam.zip.047](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/Hisat2.HG001.bam.zip.047) | 536 870 912 |
| 048 | [Hisat2.HG001.bam.zip.048](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/Hisat2.HG001.bam.zip.048) | 536 870 912 |
| 049 | [Hisat2.HG001.bam.zip.049](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/Hisat2.HG001.bam.zip.049) | 536 870 912 |
| 050 | [Hisat2.HG001.bam.zip.050](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/Hisat2.HG001.bam.zip.050) | 536 870 912 |
| 051 | [Hisat2.HG001.bam.zip.051](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/Hisat2.HG001.bam.zip.051) | 237 005 980 |
