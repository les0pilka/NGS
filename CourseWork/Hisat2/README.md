# HG001 · HISAT2 / FreeBayes

Совместная обработка 30 пар файлов R1/R2 эталонного образца человека HG001 на сборке GRCh38.p14. Получено 209 311 511 первичных картированных записей и 5 482 789 записей VCF.

| Материал | Скачать |
| --- | --- |
| Курсовой отчёт | [PDF](HG001-HISAT2-FreeBayes.pdf) · [DOCX](HG001-HISAT2-FreeBayes.docx) |
| MultiQC | [Скачать HTML](multiqc_report.html?raw=1) и открыть в браузере |
| Итоговый VCF | [HG001.variants.vcf.gz](HG001.variants.vcf.gz) · [Скачать из релиза](https://github.com/les0pilka/NGS/releases/download/coursework-hg001-v1/Hisat2.HG001.variants.vcf.gz) · [Индекс TBI](HG001.variants.vcf.gz.tbi) |
| Итоговый BAM | [Архив из 51 томов](#тома-архива-bam) · [Индекс BAI](HG001.bam.bai) |

## Получить BAM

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
