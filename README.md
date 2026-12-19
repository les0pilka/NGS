# Результаты курсовой работы

[NGSMe 0.6.9](Soft/NGSMe/) включает [MapMe 0.2.18](Soft/NGSMe/third_party/mapme/) для Linux и WSL. В разделе [Soft](Soft/) доступны [дистрибутив NGSMe](Soft/NGSMe-0.6.9.zip), [отдельный архив MapMe](Soft/mapme-0.2.18-linux-x86_64.tar.gz), контрольные суммы, инструкции и [презентации](Soft/Presentations/).

## Анализ HG001 на GRCh38.p14

[Сравнение двух версий MapMe, HISAT2, GEM3 и BWA](CourseWork/) · [PDF](CourseWork/HG001-MapMe-HISAT2-GEM3-BWA.pdf) · [DOCX](CourseWork/HG001-MapMe-HISAT2-GEM3-BWA.docx) · [Таблица результатов](CourseWork/Comparison/summary.csv)

В пяти полных циклах использованы одни и те же 30 пар файлов FASTQ. Время от начала индексации до готового BAM у MapMe 0.2.19 составило 3 ч 07 мин 22 с. Это на 15 мин 25 с меньше, чем у MapMe 0.2.18. Весь цикл занял 6 ч 45 мин 56 с. Обе версии дали F1 92,11 % при оценке малых вариантов на эталонных участках GIAB.

| Прогон и отчёты | Полный цикл | Картировано | Глубина Qualimap | F1 GIAB | Скачать |
| --- | ---: | ---: | ---: | ---: | --- |
| [MapMe 0.2.19](CourseWork/MapMe/) · CursM3 | 6:45:56 | 94,86 % | 9,43× | 92,11 % | [PDF](CourseWork/MapMe/HG001-MapMe-FreeBayes.pdf) · [DOCX](CourseWork/MapMe/HG001-MapMe-FreeBayes.docx) |
| [MapMe 0.2.18](CourseWork/old/MapMe/) · CursM2 | 6:45:00 | 94,86 % | 9,43× | 92,11 % | [PDF](CourseWork/old/MapMe/HG001-MapMe-FreeBayes.pdf) · [DOCX](CourseWork/old/MapMe/HG001-MapMe-FreeBayes.docx) |
| [HISAT2](CourseWork/Hisat2/) · CursH2 | 7:00:38 | 94,50 % | 9,38× | 90,91 % | [PDF](CourseWork/Hisat2/HG001-HISAT2-FreeBayes.pdf) · [DOCX](CourseWork/Hisat2/HG001-HISAT2-FreeBayes.docx) |
| [GEM3](CourseWork/GEM3/) · CursG2 | 8:56:39 | 98,65 % | 9,73× | 90,71 % | [PDF](CourseWork/GEM3/HG001-GEM3-FreeBayes.pdf) · [DOCX](CourseWork/GEM3/HG001-GEM3-FreeBayes.docx) |
| [BWA](CourseWork/BWA/) · CursB2 | 21:02:00 | 96,83 % | 9,58× | 90,15 % | [PDF](CourseWork/BWA/HG001-BWA-FreeBayes.pdf) · [DOCX](CourseWork/BWA/HG001-BWA-FreeBayes.docx) |

Во всех пяти проектах варианты определял FreeBayes 1.3.10. Для BWA использованы команды `aln` и `sampe`. Время рассчитано по событиям UTC. В каталогах отдельных прогонов доступны интерактивные отчёты MultiQC и таблицы Qualimap.

- [Архив предыдущего сравнения и отчёта MapMe 0.2.18](CourseWork/old/)
- [SeqMap и Strelka2](CourseWork/SeqMap/) на 27 парах файлов · [PDF](CourseWork/SeqMap/HG001-SeqMap-Strelka2.pdf) · [DOCX](CourseWork/SeqMap/HG001-SeqMap-Strelka2.docx)
