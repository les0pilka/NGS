# Результаты курсовой работы

[NGSMe 0.6.9](Soft/NGSMe/) включает [MapMe 0.2.18](Soft/NGSMe/third_party/mapme/) для Linux и WSL. В разделе [Soft](Soft/) доступны [дистрибутив NGSMe](Soft/NGSMe-0.6.9.zip), [отдельный архив MapMe](Soft/mapme-0.2.18-linux-x86_64.tar.gz), контрольные суммы, инструкции и [презентации](Soft/Presentations/).

## Анализ HG001 на GRCh38.p14

В каждом каталоге есть курсовой отчёт в PDF и DOCX, интерактивная сводка MultiQC и таблицы Qualimap. Раздел Qualimap в каждом отчёте находится на странице 10.

| Проект | Картирование и поиск вариантов | Пар файлов | Картировано | Глубина Qualimap | Отчёт |
| --- | --- | ---: | ---: | ---: | --- |
| [SeqMap](CourseWork/SeqMap/) | SeqMap и Strelka2 | 27 | 80,81 % | 7,16× | [PDF](CourseWork/SeqMap/HG001-SeqMap-Strelka2.pdf) · [DOCX](CourseWork/SeqMap/HG001-SeqMap-Strelka2.docx) |
| [CursH2](CourseWork/Hisat2/) | HISAT2 и FreeBayes | 30 | 94,50 % | 9,38× | [PDF](CourseWork/Hisat2/HG001-HISAT2-FreeBayes.pdf) · [DOCX](CourseWork/Hisat2/HG001-HISAT2-FreeBayes.docx) |
| [CursG2](CourseWork/GEM3/) | GEM3 и FreeBayes | 30 | 98,65 % | 9,73× | [PDF](CourseWork/GEM3/HG001-GEM3-FreeBayes.pdf) · [DOCX](CourseWork/GEM3/HG001-GEM3-FreeBayes.docx) |

Для SeqMap завершилось картирование 27 из 30 пар файлов. В CursH2 и CursG2 использованы все 30 пар. Доля картированных прочтений рассчитана от соответствующего входного набора. Глубина дана по всему референсу, включая позиции без покрытия.

Архивы и индексы выпуска `coursework-hg001-v1` доступны в каталогах [SeqMap](CourseWork/SeqMap/) и [Hisat2](CourseWork/Hisat2/#архив-предыдущего-анализа-hisat2). Архив HISAT2 относится к предыдущему анализу. Новые отчёты CursH2 и CursG2 сопровождаются контрольными суммами исходных файлов.
