# HG001 · SeqMap / Strelka2

Совместная обработка 27 пар файлов R1/R2 эталонного образца человека HG001 на сборке GRCh38.p14. Получено 159 586 794 первичных картированных записей и 3 590 801 записей VCF.

| Материал | Скачать |
| --- | --- |
| Курсовой отчёт | [PDF](HG001-SeqMap-Strelka2.pdf) · [DOCX](HG001-SeqMap-Strelka2.docx) |
| MultiQC | [Скачать HTML](multiqc_report.html?raw=1) и открыть в браузере |
| Qualimap 2.3 | [Результаты BAM QC](Qualimap/genome_results.txt) · [Пороги покрытия](Qualimap/genome_fraction_coverage.txt) · [MAPQ по окнам](Qualimap/mapping_quality_across_reference.txt) |
| Итоговый VCF | [HG001.variants.vcf.gz](HG001.variants.vcf.gz) · [Скачать из релиза](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/SeqMap.HG001.variants.vcf.gz) · [Индекс TBI](HG001.variants.vcf.gz.tbi) |
| Итоговый BAM | [Архив из 38 томов](#тома-архива-bam) · [Индекс BAI](HG001.bam.bai) |

## Qualimap

Для отчёта отдельно проверен общий HG001.bam по 27 парам файлов. Сводка MultiQC исходного анализа сохранена без изменений.

Средняя глубина по всем 705 последовательностям составила **7,16×**. В BAM отмечено 765 589 дубликатов. Показатель 100 % в Qualimap относится к уже отобранным картированным записям. Доля от всех исходных прочтений составила **80,81 %**.

| ≥ 1× | ≥ 5× | ≥ 10× | ≥ 20× | ≥ 30× |
| ---: | ---: | ---: | ---: | ---: |
| 81,74 % | 72,17 % | 31,97 % | 0,36 % | 0,03 % |

## Получить BAM

Из корня клонированного репозитория выполните команду. Загрузчик сохранит BAM в каталоге проекта и проверит его целостность после скачивания.

```sh
python CourseWork/download.py SeqMap --only bam
```

Размер исходного BAM — 20 099 863 757 байт. Размер VCF.gz — 68 198 403 байт. SHA-256 исходных файлов и каждого тома собраны в [манифесте](manifest.json).

## Тома архива BAM

Скачайте все тома в один каталог и откройте первый файл с расширением .001 в 7-Zip. Внутри находится HG001.bam. В Linux тома можно соединить и извлечь через unzip. Для этого способа требуется место и для архива, и для извлечённого BAM.

```sh
cat SeqMap.HG001.bam.zip.[0-9][0-9][0-9] > HG001.bam.zip
unzip HG001.bam.zip
```

| Том | Скачать | Размер, байт |
| --- | --- | ---: |
| 001 | [SeqMap.HG001.bam.zip.001](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/SeqMap.HG001.bam.zip.001) | 536 870 912 |
| 002 | [SeqMap.HG001.bam.zip.002](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/SeqMap.HG001.bam.zip.002) | 536 870 912 |
| 003 | [SeqMap.HG001.bam.zip.003](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/SeqMap.HG001.bam.zip.003) | 536 870 912 |
| 004 | [SeqMap.HG001.bam.zip.004](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/SeqMap.HG001.bam.zip.004) | 536 870 912 |
| 005 | [SeqMap.HG001.bam.zip.005](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/SeqMap.HG001.bam.zip.005) | 536 870 912 |
| 006 | [SeqMap.HG001.bam.zip.006](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/SeqMap.HG001.bam.zip.006) | 536 870 912 |
| 007 | [SeqMap.HG001.bam.zip.007](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/SeqMap.HG001.bam.zip.007) | 536 870 912 |
| 008 | [SeqMap.HG001.bam.zip.008](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/SeqMap.HG001.bam.zip.008) | 536 870 912 |
| 009 | [SeqMap.HG001.bam.zip.009](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/SeqMap.HG001.bam.zip.009) | 536 870 912 |
| 010 | [SeqMap.HG001.bam.zip.010](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/SeqMap.HG001.bam.zip.010) | 536 870 912 |
| 011 | [SeqMap.HG001.bam.zip.011](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/SeqMap.HG001.bam.zip.011) | 536 870 912 |
| 012 | [SeqMap.HG001.bam.zip.012](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/SeqMap.HG001.bam.zip.012) | 536 870 912 |
| 013 | [SeqMap.HG001.bam.zip.013](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/SeqMap.HG001.bam.zip.013) | 536 870 912 |
| 014 | [SeqMap.HG001.bam.zip.014](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/SeqMap.HG001.bam.zip.014) | 536 870 912 |
| 015 | [SeqMap.HG001.bam.zip.015](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/SeqMap.HG001.bam.zip.015) | 536 870 912 |
| 016 | [SeqMap.HG001.bam.zip.016](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/SeqMap.HG001.bam.zip.016) | 536 870 912 |
| 017 | [SeqMap.HG001.bam.zip.017](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/SeqMap.HG001.bam.zip.017) | 536 870 912 |
| 018 | [SeqMap.HG001.bam.zip.018](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/SeqMap.HG001.bam.zip.018) | 536 870 912 |
| 019 | [SeqMap.HG001.bam.zip.019](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/SeqMap.HG001.bam.zip.019) | 536 870 912 |
| 020 | [SeqMap.HG001.bam.zip.020](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/SeqMap.HG001.bam.zip.020) | 536 870 912 |
| 021 | [SeqMap.HG001.bam.zip.021](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/SeqMap.HG001.bam.zip.021) | 536 870 912 |
| 022 | [SeqMap.HG001.bam.zip.022](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/SeqMap.HG001.bam.zip.022) | 536 870 912 |
| 023 | [SeqMap.HG001.bam.zip.023](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/SeqMap.HG001.bam.zip.023) | 536 870 912 |
| 024 | [SeqMap.HG001.bam.zip.024](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/SeqMap.HG001.bam.zip.024) | 536 870 912 |
| 025 | [SeqMap.HG001.bam.zip.025](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/SeqMap.HG001.bam.zip.025) | 536 870 912 |
| 026 | [SeqMap.HG001.bam.zip.026](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/SeqMap.HG001.bam.zip.026) | 536 870 912 |
| 027 | [SeqMap.HG001.bam.zip.027](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/SeqMap.HG001.bam.zip.027) | 536 870 912 |
| 028 | [SeqMap.HG001.bam.zip.028](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/SeqMap.HG001.bam.zip.028) | 536 870 912 |
| 029 | [SeqMap.HG001.bam.zip.029](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/SeqMap.HG001.bam.zip.029) | 536 870 912 |
| 030 | [SeqMap.HG001.bam.zip.030](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/SeqMap.HG001.bam.zip.030) | 536 870 912 |
| 031 | [SeqMap.HG001.bam.zip.031](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/SeqMap.HG001.bam.zip.031) | 536 870 912 |
| 032 | [SeqMap.HG001.bam.zip.032](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/SeqMap.HG001.bam.zip.032) | 536 870 912 |
| 033 | [SeqMap.HG001.bam.zip.033](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/SeqMap.HG001.bam.zip.033) | 536 870 912 |
| 034 | [SeqMap.HG001.bam.zip.034](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/SeqMap.HG001.bam.zip.034) | 536 870 912 |
| 035 | [SeqMap.HG001.bam.zip.035](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/SeqMap.HG001.bam.zip.035) | 536 870 912 |
| 036 | [SeqMap.HG001.bam.zip.036](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/SeqMap.HG001.bam.zip.036) | 536 870 912 |
| 037 | [SeqMap.HG001.bam.zip.037](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/SeqMap.HG001.bam.zip.037) | 536 870 912 |
| 038 | [SeqMap.HG001.bam.zip.038](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/SeqMap.HG001.bam.zip.038) | 235 640 245 |
