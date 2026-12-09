# Real FastQC regression fixtures

Downloaded unchanged on 2026-11-02 from [MultiQC/test-data](https://github.com/MultiQC/test-data/tree/main/data/modules/fastqc). Upstream license: MIT, copyright Phil Ewels; retained in `LICENSE.MultiQC`. These files are public offline regression inputs, not analyzer-generated examples.

| File | Upstream path | SHA-256 |
| --- | --- | --- |
| SRR1067505_1_fastqc.zip | data/modules/fastqc/v0.11.2/SRR1067505_1_fastqc.zip | 4f3d5e724969a6eae4a20ca3ff0af0f3816d1d3a9eabe689d9a51dc6b5f11629 |
| SRR1067503_v10_1_fastqc.zip | data/modules/fastqc/v0.10.1/SRR1067503_v10_1_fastqc.zip | 214fed2278b7cd77e483f92d3c9083d81dbf8e48056702e9e62cfdb0ee7111c0 |
| empty_fastqc.zip | data/modules/fastqc/zero_reads/empty_fastqc.zip | 2ba7a592a4a5f3beadf25c87c1fe217ebe5308fdbe8979933b223f6ed7793897 |

The 0.11.2 report contains 18,361,776 reads and a real tile-quality defect. It must produce diagnostic investigation without automatically requesting end trimming. The empty report declares FastQC 0.11.9 and zero reads; it must produce INSUFFICIENT_DATA.

The 0.10.1 fixture is internally inconsistent upstream: data Filename is `SRR1067503_v10_1.fastq.gz`, summary Filename is `SRR1067503_1.fastq.gz`. The unchanged archive is **expected to be rejected**. A separate test wraps its unchanged data text without summary to verify legacy headers, trailing tabs and `Total Duplicate Percentage`; this derived wrapper is explicitly not presented as an unchanged real ZIP. Adapter Content is absent in that old report.

Synthetic, controlled reports are built by `tests/fastqc_fixtures.py`, clearly separate from these real files. Their `0.12.1` header is a format fixture, not evidence of running a particular FastQC version.
