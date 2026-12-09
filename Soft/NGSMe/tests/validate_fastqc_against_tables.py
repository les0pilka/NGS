"""Cross-check the public Analyzer JSON against the original FastQC text tables.

This is an independent check for a real paired-end report in the HG001 benchmark.
Only Python's standard library is used. No Analyzer parser or rules are imported.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path
from zipfile import ZipFile


def tables(path):
    with ZipFile(path) as archive:
        name, = [n for n in archive.namelist() if n.split('/')[-1] == 'fastqc_data.txt']
        lines = archive.read(name).decode('utf-8').splitlines()
    modules, columns = {}, {}
    for block in '\n'.join(lines[1:]).split('>>END_MODULE'):
        content = block.strip().splitlines()
        if not content:
            continue
        name = content[0].split('\t')[0][2:]
        modules[name] = [line.split('\t') for line in content[1:] if not line.startswith('#')]
        if name == 'Adapter Content':
            columns[name] = next(line[1:].split('\t') for line in content[1:] if line.startswith('#Position'))
    return lines[0].split('\t')[1], modules, columns


def verify(report_path, archives, pairs):
    report = json.loads(report_path.read_text())
    checks = {}
    if report['context']['mode'] != 'pe':
        raise ValueError('Expected paired-end report')
    for side, path in zip(('R1','R2'), archives):
        version, data, columns = tables(path)
        basic = dict(data['Basic Statistics'])
        metrics = {(entry['module'],m['name']):m['value'] for m in report['metrics'] if m['read'] == side
                   for entry in m['evidence']}
        if basic['Filename'] != metrics['Basic Statistics','filename'] or int(basic['Total Sequences']) != pairs:
            raise ValueError(f'{side} input file or read count differs')
        if report['extensions']['ngsme.legacy']['fastqc_version'][side] != version:
            raise ValueError(f'{side} FastQC version differs')
        quality = data['Per base sequence quality']
        spans = [int(row[0].split('-')[-1])-int(row[0].split('-')[0])+1 for row in quality]
        seq_quality = [(float(q),float(n)) for q,n in data['Per sequence quality scores']]
        gc = [(float(q),float(n)) for q,n in data['Per sequence GC content']]
        gc_count = math.fsum(n for _,n in gc)
        lengths = [int(v) for v in basic['Sequence length'].split('-')]
        independent = dict(total_sequences=int(basic['Total Sequences']), min_length=lengths[0],
            max_length=lengths[-1], minimum_median_q=min(float(row[2]) for row in quality),
            position_weighted_mean_q=math.fsum(float(row[1])*w for row,w in zip(quality,spans))/sum(spans),
            mean_gc_percent=math.fsum(q*(n/gc_count) for q,n in gc),
            positions_median_at_least_q30_percent=100*sum(w for row,w in zip(quality,spans) if float(row[2]) >= 30)/sum(spans),
            reads_below_mean_q20_percent=100*sum(n for q,n in seq_quality if q < 20)/sum(n for _,n in seq_quality),
            gc_percent=float(basic['%GC']), maximum_percent=max(float(row[1]) for row in data['Per base N content']))
        # Standard Illumina adapter columns in the supplied FastQC reports are
        # cumulative percentages. Take the largest single curve, never their sum.
        adapter_rows = data['Adapter Content']
        adapter_indices = [i for i,label in enumerate(columns['Adapter Content']) if i and 'poly' not in label.lower()]
        independent['max_single_adapter_percent'] = max(float(row[i]) for row in adapter_rows for i in adapter_indices)
        for i,label in enumerate(columns['Adapter Content'][1:],1):
            independent[label + ': final_percent'] = float(adapter_rows[-1][i])
        source_modules = dict(total_sequences='Basic Statistics', min_length='Basic Statistics',
            max_length='Basic Statistics', gc_percent='Basic Statistics', minimum_median_q='Per base sequence quality',
            positions_median_at_least_q30_percent='Per base sequence quality', maximum_percent='Per base N content',
            position_weighted_mean_q='Per base sequence quality', mean_gc_percent='Per sequence GC content',
            reads_below_mean_q20_percent='Per sequence quality scores')
        for name,value in independent.items():
            key = (source_modules.get(name,'Adapter Content'),name)
            if key not in metrics or not math.isclose(metrics[key],value,rel_tol=1e-10,abs_tol=1e-10):
                raise ValueError(f'{side} {key}: ZIP {value}, Analyzer {metrics.get(key)}')
        checks[side] = dict(version=version, filename=basic['Filename'], checked=independent,
                            zip_sha256=hashlib.sha256(path.read_bytes()).hexdigest())
    return dict(checks=checks, decision=report['preprocessing_plan']['decision'],
                completeness=report['completeness'], modules=len(report['module_assessments']))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ('report', 'r1', 'r2', 'output'):
        parser.add_argument('--'+key, required=True, type=Path)
    parser.add_argument('--pairs', required=True, type=int)
    args = parser.parse_args()
    result = verify(args.report, (args.r1,args.r2), args.pairs)
    args.output.write_text(json.dumps(result,indent=2,ensure_ascii=False)+'\n')
