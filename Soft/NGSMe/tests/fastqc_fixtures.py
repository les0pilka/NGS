"""Synthetic FastQC-format ZIPs for controlled rules/error tests, not real data."""
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile


def data_text(filename="sample_R1.fastq.gz", adapter=0.0, tail_q=None, local_q=None,
              n_tail=0.0, duplication=10.0, bias=False, missing=(), reverse=False, count=1000,
              adapter_label="Illumina Universal Adapter", length_rows=None, overrepresented=None,
              read_length=100, sequence_length=None):
    def module(name, headers, rows, status="pass", annotation=None):
        lines = [f">>{name}\t{status}"]
        if annotation:
            lines.append(annotation)
        if headers:
            lines.append("#" + "\t".join(headers))
        lines.extend("\t".join(map(str, row)) for row in rows)
        lines.append(">>END_MODULE")
        return "\n".join(lines)
    quality, adapters, ns, composition, tiles = [], [], [], [], []
    for start in range(1, read_length + 1, 10):
        end = min(start + 9, read_length)
        q = tail_q if tail_q is not None and start > read_length * 0.7 else 35
        if local_q is not None and start == 41:
            q = local_q
        quality.append([f"{start}-{end}", q, q, q-1, q+1, q-2, q+2])
        adapters.append([f"{start}-{end}", adapter * end / read_length])
        ns.append([f"{start}-{end}", n_tail if start > read_length * 0.8 else 0])
        composition.append([f"{start}-{end}", 25, 55 if bias and start == 1 else 25,
                            0 if bias and start == 1 else 25, 20 if bias and start == 1 else 25])
        tiles.append([1101, f"{start}-{end}", 0])
    if sequence_length is None:
        occupied = [str(row[0]).split('-') for row in (length_rows or [[read_length, count]]) if row[1] > 0]
        sequence_length = f"{min(int(row[0]) for row in occupied)}-{max(int(row[-1]) for row in occupied)}" if occupied else '0'
    specs = [
        ("Basic Statistics", ["Measure", "Value"], [["Filename", filename], ["Total Sequences", count],
            ["Sequence length", sequence_length], ["%GC", 50], ["Encoding", "Sanger / Illumina 1.9"]]),
        ("Per base sequence quality", ["Base", "Mean", "Median", "Lower Quartile", "Upper Quartile", "10th Percentile", "90th Percentile"], quality),
        ("Adapter Content", ["Position", adapter_label], adapters),
        ("Per base N content", ["Base", "N-Count"], ns),
        ("Sequence Length Distribution", ["Length", "Count"], length_rows or [[read_length, count]]),
        ("Per base sequence content", ["Base", "G", "A", "T", "C"], composition),
        ("Per sequence GC content", ["GC Content", "Count"], [[40, 100], [50, 800], [60, 100]]),
        ("Per tile sequence quality", ["Tile", "Base", "Mean"], tiles),
        ("Overrepresented sequences", ["Sequence", "Count", "Percentage", "Possible Source"] if overrepresented else [], overrepresented or []),
    ]
    modules = [(name, module(name, header, rows)) for name, header, rows in specs]
    modules.append(("Sequence Duplication Levels", module("Sequence Duplication Levels",
        ["Duplication Level", "Percentage of deduplicated", "Percentage of total"], [[1, 100, 100]],
        annotation=f"#Total Deduplicated Percentage\t{100 - duplication}")))
    modules = [(name, body) for name, body in modules if name not in missing]
    if reverse:
        modules.reverse()
    return "##FastQC\t0.12.1\n" + "\n".join(body for _, body in modules) + "\n"


def write_zip(path, text=None, filename="sample_R1.fastq.gz", summary=True, **kwargs):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    text = text if text is not None else data_text(filename=filename, **kwargs)
    with ZipFile(path, "w", ZIP_DEFLATED) as archive:
        archive.writestr("unexpected folder/report/fastqc_data.txt", text)
        if summary:
            entries = [line[2:].split("\t") for line in text.splitlines() if line.startswith(">>") and line != ">>END_MODULE"]
            archive.writestr("unexpected folder/report/summary.txt", "\n".join(
                f"{status.upper()}\t{name}\t{filename}" for name, status in entries) + "\n")
    return path


if __name__ == "__main__":
    import sys
    # Used by the Bash FastQC test double; the analyzer itself is never mocked.
    write_zip(sys.argv[1], filename=sys.argv[2])
