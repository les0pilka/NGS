"""Recompute published monitor metrics directly from the Linux journals of a completed run.

python tests/verify_monitor_cycle_linux.py PROJECT [--run-id UUID] [--control] [--output FILE]
The optional control is the three-lane C3F fixture used for NGSMe acceptance.
"""
import argparse
import json
from collections import defaultdict
from pathlib import Path

from verify_quality_cycle_linux import verify as verify_science
from verify_cutadapt_hisat3n_freebayes import calls as normalized_freebayes_calls


def records(path):
    with path.open(encoding='utf8') as stream:
        for line in stream:
            yield json.loads(line)


def intervals(pairs):
    """Independent sweep over starts/ends, including intervals with identical endpoints."""
    points = defaultdict(int)
    total = 0
    for a, b in pairs:
        assert a <= b
        points[a] += 1
        points[b] -= 1
        total += b - a
    busy = occupancy = concurrency = 0
    previous = min(points)
    for t, change in sorted(points.items()):
        if occupancy:
            busy += t - previous
        occupancy += change
        concurrency = max(concurrency, occupancy)
        previous = t
    assert occupancy == 0
    return dict(span_s=(max(points)-min(points))/1e9, active_s=busy/1e9,
                task_sum_s=total/1e9, tasks=len(pairs), concurrency=concurrency)


def verify(project, run_id=None, control=False, bcftools='bcftools'):
    science = verify_science(project, run_id)
    rid = science['run_id']
    out = project/'Results'/rid
    monitored = out/'reports/Monitoring'
    summary = json.loads((monitored/'summary.json').read_bytes())
    assert summary['run_id'] == rid and not summary['owner_lost']
    run = json.loads((project/'runs'/rid/'run_summary.json').read_bytes())
    assert Path(run['monitoring']) == monitored/'summary.json'
    raw_rss, raw_pss, samples = [], [], 0
    for sample in records(monitored/'samples.jsonl'):
        rows = sample['processes']
        assert len({r[0] for r in rows}) == len(rows)
        raw_rss.append(sum(r[2] for r in rows))
        if sample['pss_sample'] and all(r[3] is not None for r in rows):
            raw_pss.append(sum(r[3] for r in rows))
        samples += 1
    assert max(raw_rss) == summary['memory']['peak_rss_bytes']
    assert max(raw_pss, default=None) == summary['memory']['peak_pss_bytes']
    assert samples == summary['sample_count']

    files = {}
    disk_peak = logical_peak = disk_samples = 0
    for sample in records(monitored/'disk.jsonl'):
        for name in sample['gone']:
            del files[name]
        for name, dev, ino, size, blocks in sample['files']:
            files[name] = ((dev, ino), (size, blocks))
        unique = dict(files.values())
        logical = sum(v[0] for v in unique.values())
        allocated = sum(v[1] for v in unique.values())
        assert (logical, allocated) == (sample['logical'], sample['allocated'])
        disk_peak = max(disk_peak, allocated)
        logical_peak = max(logical_peak, logical)
        disk_samples += 1
    assert (logical_peak, disk_peak) == (summary['peak_logical_bytes'], summary['peak_allocated_bytes'])
    artifacts = {v['path']: v for v in records(monitored/'files.jsonl')}
    assert len(artifacts) == summary['file_count']
    retired = {}
    for row in records(monitored/'events.jsonl'):
        if row['event'] == 'file.sizes' and row['reason'] == 'bam.retired':
            for path, _, _, size, _ in row['files']:
                if Path(path).suffix != '.bam':
                    continue
                name = str(Path(path).relative_to(project))
                assert size > 0 and artifacts[name]['peak_bytes'] >= size
                assert not artifacts[name]['present_at_end'] and not (project/name).exists()
                retired[name] = size

    processes = {v['key']: v for v in records(monitored/'processes.jsonl')}
    assert len(processes) == summary['process_count']
    cmds = json.loads((monitored/'commands.json').read_bytes())['commands']
    direct = []
    merge = []
    assert len(cmds) == summary['command_count']
    for cmd in cmds:
        assert len(cmd['pipeline']) == len(cmd['children']) and cmd['cwd']
        for argv, child in zip(cmd['pipeline'], cmd['children']):
            p = processes[child['key']]
            assert p['time_basis'] == 'launch_to_wait4'
            assert p['duration_s'] == (child['end_ns']-child['start_ns'])/1e9
            assert p['wait4_peak_bytes'] == child['wait4_peak_bytes']
            direct.append(p)
            if Path(argv[0]).name == 'samtools' and argv[1:2] == ['merge']:
                merge.append((child['start_ns'], child['end_ns']))
    groups = defaultdict(list)
    for task in summary['tasks']:
        assert task['status'] == 'succeeded'
        groups[task['stage']].append((task['t'], task['end_ns']))
    if merge:
        groups['mapping.samtools_merge'] = merge
    stages = {}
    for name, pairs in groups.items():
        measured = intervals(pairs)
        actual = summary['stages'][name]
        assert all(actual[k] == measured[k] for k in ('tasks', 'span_s', 'active_s', 'task_sum_s'))
        stages[name] = dict(actual, max_simultaneous_tasks=measured['concurrency'])
    overlap = 0
    align = groups['mapping.align']
    if groups.get('mapping.merge'):
        both = intervals(align + groups['mapping.merge'])['active_s']
        overlap = stages['mapping.align']['active_s'] + stages['mapping.merge']['active_s'] - both

    pdfs = {}
    for mode, pdf in science['pdf'].items():
        resource = json.loads(Path(pdf['path']).with_suffix('.resources.json').read_bytes())
        assert resource['elapsed_s'] > 0 and resource['wait4_peak_rss_bytes'] > 0 and resource['exit_code'] == 0
        pdfs[mode] = dict(pdf, elapsed_s=resource['elapsed_s'], peak_rss_bytes=resource['wait4_peak_rss_bytes'])
    assert set(pdfs) == {'brief', 'full'}
    calls = []
    if control:
        reference=project/'runs'/rid/'mapping/reference/work/inputs/reference.fa'
        assert Path(str(reference)+'.fai').is_file()
        for name in science['vcf_records']:
            variants=normalized_freebayes_calls(bcftools,out/name,reference)
            calls.extend([v['pos'],v['ref'],v['alt'],v['gt']] for v in variants)
        assert science['lanes'] == 3 and science['bam_records'] == 16688
        assert calls == [[5002,'A','T','0/1'],[10003,'T','A','1/1'],[15000,'CT','C','0/1']]
        assert len(align) == 3 and len(merge) == 2 and stages['mapping.align']['max_simultaneous_tasks'] == 2
        assert retired and len(summary['decisions']) >= 3
        assert summary['stages']['processing.decision']['tasks'] == 3
        assert all(d['start_ns'] <= d['t'] <= d['end_ns'] for d in summary['decisions'].values())
    return dict(version=science['version'], run_id=rid, project=str(project), sample=science['sample'],
                control='three-lane deterministic C3F' if control else None, elapsed_s=summary['elapsed_s'],
                peak_rss_bytes=max(raw_rss), peak_pss_bytes=max(raw_pss,default=None), samples=samples,
                disk_samples=disk_samples, observed_processes=len(processes), directly_measured_processes=len(direct),
                directly_measured_between_samples=sum('first_ns' not in p for p in direct),
                commands=len(cmds), tracked_files=len(artifacts), peak_allocated_bytes=disk_peak,
                peak_logical_bytes=logical_peak, retired_bam_sizes=retired, stages=stages,
                mapping_merge_overlap_s=round(overlap,9), bam_records=science['bam_records'],
                duplicate_flags=science['duplicate_flags'], verified_files=science['verified_files'],
                vcf_records=science['vcf_records'],calls=calls if control else None, pdf=pdfs)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('project', type=Path)
    parser.add_argument('--run-id')
    parser.add_argument('--control', action='store_true')
    parser.add_argument('--bcftools',default='bcftools',help='bcftools for normalizing control alleles')
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    result = verify(args.project.resolve(), args.run_id, args.control, args.bcftools)
    report = json.dumps(result, indent=2, ensure_ascii=False) + '\n'
    if args.output: args.output.write_text(report,encoding='utf8')
    print(report,end='')
