# Результаты курсовой работы

[NGSMe 0.6.9](Soft/NGSMe/) включает [MapMe 0.2.20](Soft/NGSMe/third_party/mapme/) для Linux и WSL. В разделе [Soft](Soft/) доступны [дистрибутив NGSMe](Soft/NGSMe-0.6.9.zip), [отдельный архив MapMe](Soft/mapme-0.2.20-linux-x86_64.tar.gz), контрольные суммы, инструкции и [презентации](Soft/Presentations/).

## Анализ HG001 на GRCh38.p14

| Картирование → поиск вариантов | Пар FASTQ | Полный цикл | Картировано | Глубина Qualimap | F1 GIAB | Отчёт |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| **[SeqMap → Strelka2](CourseWork/SeqMap/)** | **27** | **—** | **80,81 %** | **7,16×** | **66,11 %** | **[PDF](CourseWork/SeqMap/HG001-SeqMap-Strelka2.pdf) · [DOCX](CourseWork/SeqMap/HG001-SeqMap-Strelka2.docx)** |
| [MapMe 0.2.19 → FreeBayes](CourseWork/MapMe/) | 30 | 6:45:56 | 94,86 % | 9,43× | 92,11 % | [PDF](CourseWork/MapMe/HG001-MapMe-FreeBayes.pdf) · [DOCX](CourseWork/MapMe/HG001-MapMe-FreeBayes.docx) |
| [MapMe 0.2.18 → FreeBayes](CourseWork/old/MapMe/) | 30 | 6:45:00 | 94,86 % | 9,43× | 92,11 % | [PDF](CourseWork/old/MapMe/HG001-MapMe-FreeBayes.pdf) · [DOCX](CourseWork/old/MapMe/HG001-MapMe-FreeBayes.docx) |
| [HISAT2 → FreeBayes](CourseWork/Hisat2/) | 30 | 7:00:38 | 94,50 % | 9,38× | 90,91 % | [PDF](CourseWork/Hisat2/HG001-HISAT2-FreeBayes.pdf) · [DOCX](CourseWork/Hisat2/HG001-HISAT2-FreeBayes.docx) |
| [GEM3 → FreeBayes](CourseWork/GEM3/) | 30 | 8:56:39 | 98,65 % | 9,73× | 90,71 % | [PDF](CourseWork/GEM3/HG001-GEM3-FreeBayes.pdf) · [DOCX](CourseWork/GEM3/HG001-GEM3-FreeBayes.docx) |
| [BWA → FreeBayes](CourseWork/BWA/) | 30 | 21:02:00 | 96,83 % | 9,58× | 90,15 % | [PDF](CourseWork/BWA/HG001-BWA-FreeBayes.pdf) · [DOCX](CourseWork/BWA/HG001-BWA-FreeBayes.docx) |

**SeqMap → Strelka2** — основной проект курсовой работы. Он охватывает 27 из 30 пар файлов FASTQ. В таблице приведён F1 для всех записей Strelka2. Для записей со статусом `PASS` он составил 37,35 %. Время полного цикла не зафиксировано.

В каталогах отдельных запусков доступны интерактивные отчёты MultiQC и таблицы Qualimap.

### Сравнение пяти полных циклов с FreeBayes

[Сравнение двух версий MapMe, HISAT2, GEM3 и BWA](CourseWork/) · [PDF](CourseWork/HG001-MapMe-HISAT2-GEM3-BWA.pdf) · [DOCX](CourseWork/HG001-MapMe-HISAT2-GEM3-BWA.docx) · [Данные пяти запусков (CSV)](CourseWork/Comparison/summary.csv)

Во всех пяти запусках обработали одни и те же 30 пар файлов FASTQ. Варианты определяли с помощью FreeBayes 1.3.10. Для BWA использовали команды `aln` и `sampe`. Длительность рассчитали по меткам UTC.

Время от начала индексации до готового BAM у MapMe 0.2.19 составило 3 ч 07 мин 22 с. Это на 15 мин 25 с меньше, чем у MapMe 0.2.18. Весь цикл занял 6 ч 45 мин 56 с. Обе версии дали F1 92,11 % при оценке малых вариантов на эталонных участках GIAB.

- [Архив предыдущего сравнения и отчёта MapMe 0.2.18](CourseWork/old/)
