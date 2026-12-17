"""Benchmark NGSMe MappingRun with 400 synthetic pairs and the external MapMe v1 model.

Requires Python 3.11+, a sibling MapMe checkout, the matching MapMe executable and SAMtools.
Run with --binary PATH --samtools PATH --out NEW_DIRECTORY. All run folders are retained.
"""
import argparse
from collections import Counter
from contextlib import contextmanager, redirect_stdout
from datetime import datetime
from fractions import Fraction
import hashlib
import os
from pathlib import Path
from statistics import median
import sys
from time import perf_counter_ns
from unittest.mock import patch

PROJECT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(PROJECT), str(PROJECT.parent/'MapMe/tools/mapq')]
import compare_flow_0214 as flow
import compare_lanes_0214 as lanes
from ngsme_history import NGSME_VERSION, calling, genome_plan, mapme_adapter as native, mapme_groups
from ngsme_history.genome_mapping import MappingRun
from ngsme_history.io import atomic, digest, encoded, read_json
from ngsme_history.validation import require


LIMITS = {1: Fraction(105, 100), 8: Fraction(90, 100)}


class ControlRun(MappingRun):
    def command(self, cmd):
        """Run local binaries directly. Only this synthetic control uses an unbound model."""
        argv = list(cmd['argv'])
        if argv[1] == 'map':
            argv[argv.index('--mapq-model')+1] = str(lanes.V1)
        return argv


@contextmanager
def synthetic_model(identity):
    model_id = read_json(lanes.V1)['payload']['model_id']

    def check_v1(row):
        require(row['version'] == native.VERSION and row['mapq_policy'] == 'calibrated'
                and row['model_id'] == model_id and row['model_sha256'] == identity['model_sha256'],
                'Unexpected synthetic calibration')

    with patch.multiple(native, REFERENCE_SHA256=identity['reference_sha256'], MODEL_SHA256=identity['model_sha256'],
                        check_calibration=check_v1, WARNING='Synthetic benchmark with external MAPQ v1'):
        yield


def prepare_point(args, project, count, identity, tools):
    raw = project/'FastQ'
    raw.mkdir(parents=True)
    rows = lanes.split_control(args.out, raw, identity['pairs'], count)
    for i, row in enumerate(rows, 1):
        row['input_set_id'] = row['read_group_id'] = f'J{i:04}'
    names, hashes = lanes.fastq_identity(rows, identity['pairs'])
    config = dict(schema_version='2.0.0', mapper='mapme', mode='pe', sample_id='control',
                  reference=str(args.reference), mapme_index=str(args.index), trimmer='cutadapt',
                  caller='freebayes', bqsr='skip', save_space=False,
                  resources=dict(cpu=4, memory_mb=3072, sort_memory_mb=64),
                  read_libraries={r['read_group_id']: r['library_id'] for r in rows})
    plans = {}
    for arm in 'SG':
        path = project/f'config-{arm}.json'
        atomic(path, encoded(config if arm == 'S' else dict(config, mapme_group_size=count), True))
        plan = genome_plan.prepare(path, project, tools, 'unused')
        genome_plan.validate_mapper_version(plan)
        plans[arm] = plan
    require(plans['S']['jobs'] == plans['G']['jobs'] and plans['S']['resources'] == plans['G']['resources'],
            'Different jobs or resource caps between arms')
    selected = {}
    for job, row in zip(plans['S']['jobs'], rows, strict=True):
        gid = job['id']
        require(gid == row['input_set_id'] and job['roles'] == {'R1':row['r1'], 'R2':row['r2']},
                'Unexpected input order')
        selected[gid] = dict(dataset_id=gid, roles=job['roles'], read_count=names[gid]['pairs'] * 2,
                             signatures={p:calling.signature(p) for p in job['roles'].values()})
    return plans, selected, rows, names, hashes


def condition_cache(args, rows, mode):
    """Only touch data files just created in the new control directory."""
    inputs = [args.reference, *(p for p in args.index.rglob('*') if p.is_file()),
              *(Path(r[key]) for r in rows for key in ('r1', 'r2'))]
    for path in inputs:
        require(path.resolve() == path and args.out in path.parents and path.stat().st_nlink == 1,
                f'Expected a private benchmark file: {path}')
        with path.open('rb') as stream:
            if mode == 'cold':
                os.fsync(stream.fileno())
                os.posix_fadvise(stream.fileno(), 0, 0, os.POSIX_FADV_DONTNEED)
            else:
                while stream.read(1024**2):
                    pass


def command_times(root):
    # The runner polls children. These wall times can overlap and include its polling delay.
    totals = Counter()
    for path in root.rglob('commands.json'):
        for cmd in read_json(path):
            require(not any(cmd['exit_codes']), f'Failed command in {path}')
            start, end = (datetime.fromisoformat(cmd[key]) for key in ('started_at', 'finished_at'))
            label = cmd['label']
            key = {'MapMe':'map', 'SAMtools merge':'merge', 'BAM index':'index',
                   'Группа прочтений и сортировка BAM MapMe':'sort'}.get(label, 'checks_and_reference')
            totals[key] += round((end-start).total_seconds()*1e9)
    return dict(totals)


def verify(sam, run, bam, rows, names, identity, arm):
    """Independently decode native, sorted, merged and BAI-retrieved records."""
    root = run.root
    checkpoints_during_map = 0
    if arm == 'G':
        journal = read_json(root/mapme_groups.JOURNAL)
        require(len(journal['groups']) == 1, 'Resource limits split this control across multiple manifests')
        group, = journal['groups']
        require(group['lanes'] == list(names) and group['lanes_mapped'] == len(rows)
                and not group['lanes_reused'], 'Unexpected group composition or reuse')
        checkpoints_during_map = sum(c['mapper_running'] for c in group['checkpoints'])
        folders = [root/'groups'/group['id']/'work']
    else:
        folders = [root/'jobs'/gid/'work' for gid in names]
    observed, mapped = {}, []
    native_stats = Counter()
    peak_rss = 0
    refs = list(run.contigs.items())
    for work in folders:
        summary = read_json(work/native.SUMMARY)
        require(summary['config']['mapme_version'] == native.VERSION and summary['config']['qname_policy'] == 'source'
                and summary['config']['index_reference_sha256'] == identity['reference_sha256']
                and summary['mapq']['reference_identity']['sha256'] == identity['reference_sha256']
                and summary['mapq']['profiles_used'] == ['P3']
                and summary['counters']['index_load_count'] == summary['mapq']['model_load_count'] == 1,
                f'Unexpected binary, reference, configuration or load count in {work}')
        native_stats.update(index_loads=summary['counters']['index_load_count'],
                            model_loads=summary['mapq']['model_load_count'],
                            wall_seconds=summary['resources']['wall_seconds'],
                            bam_bytes=summary['counters']['bam_bytes_written'])
        peak_rss = max(peak_rss, summary['resources']['process_peak_rss_bytes'])
        batch = []
        for ordinal, row in enumerate(summary['input_sets'], 1):
            expected = rows[len(observed)]
            gid = expected['read_group_id']
            require(all(row[key] == value for key, value in expected.items()), 'Unexpected lane identity')
            path = lanes.lane_bam(work/native.OUTPUT, row, ordinal)
            observed[gid] = lanes.verify_lane(path, row, names[gid])
            batch.append(observed[gid])
            native_refs, records = flow.decode(sam, path, [row], False)
            kept = [(line, rg) for line, rg in records if not int(line.split('\t', 2)[1]) & 4]
            sorted_bam = root/'jobs'/gid/'reads.bam'
            require(native_refs == refs and flow.decode(sam, sorted_bam, [row], True) == (refs, kept),
                    f'Mapped records changed during sort of {gid}')
            mapped.extend(kept)
        sample, = summary['samples']
        for report in (sample, summary):
            lanes.check_metrics(report, lanes.rollup(batch))
    require(list(observed) == list(names), 'Missing or reordered lane')
    total = lanes.rollup(list(observed.values()))
    records = sorted(mapped)
    indexed = flow.decode(sam, bam, rows, True, *run.contigs, '*')
    require(indexed == flow.decode(sam, bam, rows, True) == (refs, records), 'Merge or BAI mismatch')
    stats = read_json(bam.parent/'verification.json')
    require(stats['records'] == stats['primary_mapped'] == len(records) == total['mapq']['mapped']
            and stats['input_reads'] == identity['pairs'] * 2
            and all(stats[k] == total['mapq'][k] for k in ('mapped_mapq0','mapped_ge20','mapped_ge30')),
            'NGSMe and independently decoded MAPQ counts disagree')
    hashes = dict(records_sha256=hashlib.sha256(encoded(records)).hexdigest(),
                  without_rg_sha256=hashlib.sha256(encoded([s for s, _ in records])).hexdigest())
    mapper = dict(native_stats, processes=len(folders), max_process_rss_bytes=peak_rss,
                  checkpoints_observed_during_map=checkpoints_during_map, threads=summary['config']['threads'])
    return observed, total, dict(**hashes, mapper=mapper, indexed_records=len(indexed[1]),
                                 command_sum_ns=command_times(root), bam_bytes=bam.stat().st_size,
                                 bai_bytes=Path(str(bam)+'.bai').stat().st_size)


def benchmark(args, tools, identity, count, modes):
    project = args.out/f'lanes-{count}'
    plans, selected, rows, names, hashes = prepare_point(args, project, count, identity, tools)
    settings = plans['S']['resources']
    point = dict(lanes=count, resources=settings, fastq_sha256=hashes, cache={})
    oracle = None
    for mode in modes:
        trials = []
        for repeat in range(args.repeats):
            pair = dict(order='GS' if repeat % 2 else 'SG')
            for arm in pair['order']:
                directory = project/f'{mode}-{repeat+1:02}-{arm}'
                directory.mkdir()
                run = ControlRun(directory/'mapping', plans[arm])
                condition_cache(args, rows, mode)
                with (directory/'console.log').open('x') as log, redirect_stdout(log):
                    start = perf_counter_ns()
                    bam = run.run(selected)
                    elapsed = perf_counter_ns()-start
                evidence, total, stats = verify(args.samtools, run, bam, rows, names, identity, arm)
                if oracle is None:
                    oracle = evidence
                    point.update(total=total, verified_inputs=evidence, records_sha256=stats['records_sha256'],
                                 without_rg_sha256=stats['without_rg_sha256'])
                lanes.compare(oracle, evidence)
                require(point['total'] == total and point['records_sha256'] == stats['records_sha256'],
                        'Combined records or metrics changed')
                pair[arm] = dict(**stats, full_ns=elapsed, including_checks_ns=perf_counter_ns()-start,
                                 directory=str(directory.relative_to(args.out)))
            pair['serial_over_grouped'] = pair['S']['full_ns']/pair['G']['full_ns']
            trials.append(pair)
            print(f'{count} lane(s), {mode}, pair {repeat+1}/{args.repeats} {pair["order"]} '
                  f'G/S {pair["G"]["full_ns"]/pair["S"]["full_ns"]:.3f}', flush=True)
        point['cache'][mode] = dict(
            trials=trials, median_serial_over_grouped=median(t['serial_over_grouped'] for t in trials),
            median_full_ns={arm:median(t[arm]['full_ns'] for t in trials) for arm in 'SG'},
            median_including_checks_ns={arm:median(t[arm]['including_checks_ns'] for t in trials) for arm in 'SG'})
    require(lanes.fastq_identity(rows, identity['pairs']) == (names, hashes), 'FASTQs changed')
    return point


def assess(report):
    """Apply the time thresholds to paired observations without rounding the boundary."""
    results, totals = {}, Counter()
    repeats = report['paired_trials_per_condition']
    for point in report['points']:
        count = point['lanes']
        for mode, data in point['cache'].items():
            pairs = data['trials']
            require(len(pairs) == repeats and (count, mode) not in results, 'Unexpected trial count or condition')
            ratios = []
            for i, pair in enumerate(pairs):
                require(pair['order'] == ('GS' if i % 2 else 'SG'), 'Trial order must alternate')
                for arm in 'SG':
                    full, checks = pair[arm]['full_ns'], pair[arm]['including_checks_ns']
                    require(type(full) is int and type(checks) is int and 0 < full <= checks, 'Invalid duration')
                    totals.update(full_ns=full, including_checks_ns=checks, runs=1)
                ratio = Fraction(pair['G']['full_ns'], pair['S']['full_ns'])
                pair.update(grouped_over_serial=float(ratio), time_change_percent=float(100*(ratio-1)))
                ratios.append(ratio)
            paired = median(ratios)
            passed = paired <= LIMITS[count]
            times = {arm:median(t[arm]['full_ns'] for t in pairs) for arm in 'SG'}
            data.update(median_full_ns=times, median_paired_g_over_s=float(paired),
                        paired_time_change_percent=float(100*(paired-1)),
                        ratio_of_medians_g_over_s=times['G']/times['S'],
                        max_paired_g_over_s=float(LIMITS[count]), threshold_passed=passed)
            results[count, mode] = passed
            print(f'{count} lane(s), {mode}: median paired G/S {float(paired):.6f}, '
                  f'time change {data["paired_time_change_percent"]:+.3f}%, '
                  f'ratio of medians {data["ratio_of_medians_g_over_s"]:.6f}, '
                  f'limit {float(LIMITS[count]):.2f} {"passed" if passed else "missed"}', flush=True)
    complete = repeats >= 8 and set(results) == {(n, mode) for n in LIMITS for mode in ('cold', 'warm')}
    status = 'passed' if complete else 'incomplete'
    if not all(results.values()):
        status = 'threshold_not_met'
    report.update(status=status, totals=dict(totals),
                  performance=dict(scope='synthetic control only', complete=complete, automatic_enablement=False,
                                   metric='Median of within-pair G/S full wall times. Positive time change means '
                                          'slower grouped execution. Ratio of medians is descriptive only.'))
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ('binary', 'samtools', 'out'):
        parser.add_argument('--'+flag, type=lambda value:Path(value).expanduser().resolve(), required=True)
    parser.add_argument('--repeats', type=int, default=8, help='paired trials per cache mode and lane count')
    parser.add_argument('--cache', choices=('both','cold','warm'), default='both')
    parser.set_defaults(panel=None)
    args = parser.parse_args()
    modes = ['cold','warm'] if args.cache == 'both' else [args.cache]
    cold_supported = hasattr(os, 'posix_fadvise') and hasattr(os, 'POSIX_FADV_DONTNEED')
    if args.repeats < 1 or ('cold' in modes and not cold_supported):
        parser.error('Use positive repeats and --cache warm on systems without POSIX_FADV_DONTNEED')
    tools = {key:dict(command=str(path), executable=str(path), prefix=str(path.parent.parent),
                      version=flow.call(path, '--version').splitlines()[0])
             for key, path in [('mapme', args.binary), ('samtools', args.samtools)]}
    native.check_plan_version(tools)
    args.out.mkdir(parents=True, exist_ok=False)
    _, _, identity = lanes.prepare(args)
    identity['samtools_sha256'] = digest(args.samtools)
    with synthetic_model(identity):
        points = [benchmark(args, tools, identity, count, modes) for count in (1, 8)]
    for field in ('total', 'without_rg_sha256'):
        require(points[0][field] == points[1][field], f'{field} changed with lane count')
    require(all(points[0]['total']['mapq'][key] for key in ('unmapped','mapped_mapq0','mapped_ge20','mapped_ge30')),
            'Missing MAPQ control partition')
    require(digest(args.binary) == identity['binary_sha256'] and digest(args.samtools) == identity['samtools_sha256']
            and digest(lanes.V1) == identity['model_sha256'] and digest(args.reference) == identity['reference_sha256'],
            'Binary, model or reference changed')
    require(digest(args.index/'metadata.json') == identity['index_metadata_sha256']
            and all(digest(args.index/name) == row['sha256'] for name, row in identity['index_payloads'].items()),
            'Index changed')
    report = dict(equivalence_passed=True, identity=identity, ngsme_version=NGSME_VERSION, tools=tools, points=points,
                  paired_trials_per_condition=args.repeats, python_version=sys.version,
                  scope='Synthetic P3/v1. S uses the default serial mapper. G requests one manifest with checkpoints. '
                        'Full wall time covers MappingRun including private FAI, index inspection, all lane checks, '
                        'sorts, merges, BAI creation and publication. Excludes preparation, Conda, QC, calling and '
                        'independent post-run checks. Polling delays apply and command durations overlap. '
                        'Mapper wall seconds sum the native timing reports. Peak RSS covers one mapper at a time. '
                        'Cold is advisory POSIX_FADV_DONTNEED on generated FASTA, index and FASTQs only. '
                        'Warm reads those files before timing. Executables and model cache are uncontrolled.')
    atomic(args.out/'flow-summary.json', encoded(assess(report), True))


if __name__ == '__main__':
    main()
