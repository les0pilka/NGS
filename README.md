# Результаты курсовой работы

В [Soft/NGSMe](Soft/NGSMe/) находится NGSMe **0.6.5-post1** с MapMe **0.2.10** для Linux и WSL. В [Soft](Soft/) также доступны ZIP-дистрибутив, его контрольная сумма и [PDF-презентации NGSMe, MapMe, FastQC Analyzer и адаптера SeqMap → BAM](Soft/Presentations/).

[CourseWork](CourseWork/) содержит два анализа эталонного образца человека HG001. В каждом каталоге есть итоговый VCF с индексом, индекс BAM, курсовой отчёт в PDF и DOCX, интерактивный отчёт MultiQC и ссылки на тома архива BAM.

| Проект | Картировщик | Поиск вариантов |
| --- | --- | --- |
| [SeqMap](CourseWork/SeqMap/) | SeqMap с адаптером ELAND2 → BAM | Strelka2 |
| [Hisat2](CourseWork/Hisat2/) | HISAT2 | FreeBayes |

## Скачать данные

Чтобы получить BAM после клонирования репозитория, выполните из его корня одну из команд в Python 3.

```sh
python CourseWork/download.py SeqMap --only bam
python CourseWork/download.py Hisat2 --only bam
```

Загрузчик записывает `HG001.bam` рядом с индексом соответствующего проекта, проверяет SHA-256 и поддерживает продолжение после обрыва. Без `--only bam` он также проверит или скачает VCF. Для ручного извлечения ссылки на тома ZIP64 есть в каталогах проектов. При клонировании с Git LFS оба файла VCF загружаются автоматически.
