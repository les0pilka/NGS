"""Verified restart points within one incomplete full-cycle QC lane."""
import argparse
from pathlib import Path
import re
import sys

from . import bridge, checkpoints, cycle
from .io import digest, read_json
from .validation import require


def _dataset(folder, job, plan, *, processed=False):
    """Bind role order and content to the counts made in this attempt."""
    manifest = read_json(folder/'dataset.json')
    stats = read_json(folder/'counts.json')
    roles = manifest['roles']
    required = {'R1', 'R2'} if job['mode'] == 'pe' else {'SE'}
    require(manifest['mode'] == job['mode'] and stats['dataset_id'] == manifest['dataset_id']
            and stats['source_manifest_sha256'] == digest(folder/'dataset.json')
            and roles.keys() == stats['files'].keys() and required <= roles.keys()
            and (processed or roles == job['roles']), 'Манифест дорожки расходится с проверенными входами')
    inputs = {}
    for role, name in roles.items():
        path = Path(name)
        row = stats['files'][role]
        expected = {'sha256': row['sha256'], 'bytes': row['size_bytes']}
        require(row['path'] == str(path.resolve(strict=True)) and
                (processed or plan['resume_inputs'][name] == expected),
                'Изменился исходный файл дорожки ' + name)
        if processed:
            require(path.parent.parent == folder/'reads' and path.name.endswith('.fastq.gz'),
                    'Результаты триммирования не принадлежат дорожке')
        inputs[role] = dict(expected, name=path.relative_to(folder).as_posix() if processed else name)
    return manifest, inputs


def _decision(c, lane, plan, baseline):
    # IDs and the archived adapter path change on every attempt. Match the
    # actual settings and adapter bytes instead, including the candidate ID.
    decision = read_json(lane/'resolution.json')
    require(decision['status'] == 'run' and decision['tool'] == plan['trimmer']
            and decision.pop('baseline_dataset_id') == baseline['dataset_id']
            and decision.pop('source_analysis_event') == c['baseline_analysis_event'],
            'Решение о триммировании относится к другому набору данных')
    decision.pop('reasons', None)
    adapter = decision.pop('adapter_fasta', '')
    if adapter:
        decision['adapter_sha256'] = digest(adapter)
        require(decision['adapter_sha256'] == read_json(lane/'metadata.json')['adapter_sha256'],
                'Файл адаптеров изменился')
    return decision


def _reports(folder, paths, mode):
    require(len(paths) == len(set(paths)) == (2 if mode == 'pe' else 1)
            and all(p.parent == folder and p.name.endswith('_fastqc.zip')
                    and not any(ord(ch) < 32 for ch in str(p)) for p in paths),
            'Неполный или неверный набор отчётов FastQC')
    return [p for report in paths for p in (report, report.with_suffix('.html'))]


def _trim_files(lane, outputs, saved=None):
    main = lane/'main'
    reads = [main/row['name'] for row in outputs.values()]
    directory = reads[0].parent
    reports = main/'reports'/directory.name
    require(directory.parent == main/'reads' and not directory.name.startswith('.')
            and not any(ord(ch) < 32 for ch in str(directory))
            and all(p.parent == directory and p.name.endswith('.fastq.gz') for p in reads),
            'Недопустимый каталог результатов триммирования')
    if saved is None:
        files = [*reads, *(p for p in reports.rglob('*') if p.is_file())]
        if (directory/'inputs.tsv').is_file():
            files.append(directory/'inputs.tsv')
    else:
        files = list(saved)
        require(set(reads) <= saved.keys()
                and all(p in reads or p == directory/'inputs.tsv' or reports in p.parents for p in files)
                and all(saved[main/row['name']]['sha256'] == row['sha256'] for row in outputs.values()),
                'Сохранённые результаты расходятся с проверенными FASTQ')
    return directory, files


def checkpoint(path, action, phase, reports=()):
    c, h = bridge.context(path)
    plan = read_json(c['genome_plan'])
    if not checkpoints.enabled(plan):
        return []
    root, lane = Path(c['genome_root']), Path(c['run_directory'])
    jid = c['genome_job']
    require(c.get('genome') and root == h.root/'runs'/c['run_id'] and re.fullmatch(r'J[0-9]{4,}', jid)
            and lane == root/'qc'/jid, 'Неверный каталог дорожки полного цикла')
    job = next((j for j in plan['jobs'] if j['id'] == jid), None)
    require(job, 'В плане нет дорожки ' + jid)
    key = phase + '.' + jid
    if action == 'restore':
        source = checkpoints.source_for(root, plan)
        previous = {'trim': 'raw', 'post': 'trim'}.get(phase)
        if not source or previous and c.get('restored_qc') != previous + '.' + jid:
            return []
        marker = checkpoints.load(source, key)
        if marker is None:
            return []

    post = phase == 'post'
    dataset, inputs = _dataset(lane/('main' if post else 'baseline'), job, plan, processed=post)
    data = dict(inputs=inputs)
    if phase == 'trim':
        data['decision'] = _decision(c, lane, plan, dataset)
    else:
        folder = lane/('main/post' if post else 'baseline')/'fastqc'
    if action == 'save':
        if phase == 'trim':
            trimmed, data['outputs'] = _dataset(lane/'main', job, plan, processed=True)
            require(trimmed['parent_dataset_ids'] == [dataset['dataset_id']]
                    and trimmed['producer_step_ids'] == [c['last_tool_step']]
                    and trimmed['dataset_id'] == c['dataset_id'], 'Триммирование относится к другому шагу')
            _, files = _trim_files(lane, data['outputs'])
        else:
            files = _reports(folder, reports, job['mode'])
            require(all(p.stat().st_size for p in files), 'Получен пустой отчёт FastQC')
            data['reports'] = [p.name for p in reports]
        checkpoints.save(root, key, files, data)
        return []

    saved = {root/name: record for name, record in marker['files'].items()}
    prior = marker['data']
    require(all(prior.get(k) == v for k, v in data.items()) and dataset['dataset_id'] == c['dataset_id'],
            'Изменились входы или решение о триммировании для ' + jid)
    for role, filename in dataset['roles'].items():
        require(checkpoints.fingerprint(filename)['sha256'] == inputs[role]['sha256'],
                'Файл изменился после подсчёта ' + filename)
    if phase == 'trim':
        directory, files = _trim_files(lane, prior['outputs'], saved)
        result = [directory]
        step = 'reads.trim'
    else:
        result = [folder/name for name in prior['reports']]
        files = _reports(folder, result, job['mode'])
        require(set(files) == saved.keys(), 'Неверный состав отчётов FastQC')
        step = 'qc.fastqc'
    sid, _ = cycle.start_step(path, step, dataset['roles'].values(), [dataset['dataset_id']])
    checkpoints.restore(source, root, marker)
    cycle.finish_step(path, 'succeeded', 'Проверенные результаты запуска ' + source.name, files,
                      extensions={'ngsme.resumed_from': source.name})
    c, _ = bridge.context(path)
    c.update(last_tool_step=sid, restored_qc=key)
    bridge.save(path, c)
    checkpoints.save(root, key, files, prior)
    print(f'Восстановлен шаг {key} из запуска {source.name}', file=sys.stderr, flush=True)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=('save', 'restore'))
    parser.add_argument('phase', choices=('raw', 'trim', 'post'))
    parser.add_argument('context', type=Path)
    parser.add_argument('reports', type=Path, nargs='*')
    args = parser.parse_args()
    try:
        for name in checkpoint(args.context, args.action, args.phase, args.reports):
            print(name)
    except (OSError, ValueError, KeyError, IndexError, TypeError, RuntimeError) as error:
        print('Контрольная точка подготовки дорожки:', error, file=sys.stderr)
        return 1
    return 0


if __name__ == '__main__':
    sys.exit(main())
