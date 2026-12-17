"""Rebind complete read preparations and the combined alignment to the current history."""
from pathlib import Path

from . import bridge, calling, checkpoints, cycle, mapme_groups
from .io import digest, read_json
from .mapping_resume import dataset_id, reports
from .validation import require
from .writer import artifact, uid


def save_lane(root, job):
    folder = root/'qc'/job
    files = [p for p in folder.iterdir() if p.is_file()]
    for sub in ('baseline', 'main'):
        files.extend(p for p in (folder/sub).rglob('*') if p.is_file())
    return checkpoints.save(root, 'qc.'+job, sorted(files), {'job': job})


def restore_lane(context, c, h, plan, job):
    root = Path(c['genome_root'])
    source = checkpoints.source_for(root, plan)
    jid = job['id']
    marker = checkpoints.load(source, 'qc.'+jid)
    if marker is None:
        return False
    relative = Path('qc')/jid
    folder = root/relative
    require(marker['data']['job'] == jid and all(relative in Path(p).parents for p in marker['files'])
            and str(relative/'selected.json') in marker['files'], 'Подготовка относится к другой дорожке')
    checkpoints.restore(source, root, marker)
    selected = read_json(folder/'selected.json')
    sub = 'main' if selected['trimmed'] else 'baseline'
    manifest_path, stats_path = folder/sub/'dataset.json', folder/sub/'counts.json'
    manifest, stats = read_json(manifest_path), read_json(stats_path)
    require(selected['dataset_id'] == stats['dataset_id'] == manifest['dataset_id']
            and set(selected['roles']) == set(job['roles'])
            and selected['read_count'] == sum(stats['files'][k]['reads'] for k in selected['roles']),
            'Не совпадают данные подготовленных прочтений')
    roles = {}
    for role, filename in manifest['roles'].items():
        if role in selected['roles']:
            require(filename == selected['roles'][role], 'Изменён выбор подготовленных прочтений')
        if selected['trimmed']:
            path = Path(filename)
            require(source/relative/'main/reads' in path.parents, 'Обработанные прочтения вне каталога дорожки')
            rel = path.relative_to(source).as_posix()
            require(rel in marker['files'], 'Не найдены проверенные файлы тримминга')
            record = marker['files'][rel]
            roles[role] = str(root/rel)
        else:
            require(filename == job['roles'][role], 'Изменены пути исходных прочтений')
            record = plan['resume_inputs'][filename]
            roles[role] = filename
        require(record['sha256'] == stats['files'][role]['sha256'], 'Файл не соответствует проверенной статистике QC')
        stats['files'][role]['path'] = roles[role]

    c.update(plan=None, run_directory=str(folder), genome_job=jid, cycle_dependencies=[], run_status='failed',
             current_stats=str(stats_path), current_manifest=str(manifest_path), dataset_id=uid())
    bridge.save(context, c)
    sid, _ = cycle.start_step(context, 'reads.resume', [root/'genome-plan.json'])
    # Every attempt has independent IDs. Replace only run-specific JSON files,
    # never edit a hard link to a previous attempt in place.
    manifest.update(dataset_id=c['dataset_id'], roles=roles, producer_step_ids=[sid], parent_dataset_ids=[])
    cycle.write(manifest_path, manifest)
    stats.update(dataset_id=c['dataset_id'], source_manifest_sha256=digest(manifest_path))
    cycle.write(stats_path, stats)
    selected.update(origin_dataset_id=dataset_id(selected), dataset_id=c['dataset_id'], dependencies=[sid],
                    roles={k: roles[k] for k in selected['roles']})
    selected['signatures'] = {v: calling.signature(v) for v in selected['roles'].values()}
    cycle.write(folder/'selected.json', selected)
    outputs = [manifest_path, stats_path, folder/'selected.json']
    for name in ('baseline/counts.json', 'baseline/analysis/analysis.json', 'main/post/analysis/analysis.json',
                 'main/comparison/comparison.json', 'resolution.json'):
        if (folder/name).is_file() and folder/name not in outputs:
            outputs.append(folder/name)
    cycle.finish_step(context, 'succeeded', 'Проверенные результаты подготовки прочтений восстановлены', outputs,
                      extensions={'ngsme.resumed_from': source.name, 'ngsme.job': jid})
    ids = []
    for role, filename in roles.items():
        item = artifact(h.root, filename, kind='reads', producer=sid, hash_file=False)
        item.update(sha256=stats['files'][role]['sha256'], extensions={})
        ids.append({'artifact_id': bridge.register(h, c, item), 'role': 'other' if role == 'singletons' else role})
    bridge.emit(h, c, 'dataset.registered', dict(dataset_id=c['dataset_id'], sample_id=c['sample_id'], kind='reads',
                parent_dataset_ids=[], artifact_roles=ids, context=dict(mode=job['mode'], stats_path=str(stats_path),
                pairs_verified=stats['pairs_verified'], producer_step_ids=[sid], data_state=manifest['data_state'],
                origin_dataset_id=selected['origin_dataset_id'])))
    save_lane(root, jid)
    return True


def combined_files(root, plan):
    mapping = root/'mapping'
    folder = mapping/'combined'
    files = [folder/'combined.bam', folder/'combined.bam.bai', folder/'verification.json',
             mapping/'timeline.jsonl', mapping/'resource-plan.pre-index.json', mapping/'resource-plan.json']
    if 'mapme_group_size' in plan:
        files.append(mapping/mapme_groups.JOURNAL)
    return files


def combined_data(plan, selected):
    return dict(mapper=plan['mapper'], datasets={jid: dataset_id(item) for jid, item in selected.items()})


def save_combined(root, plan, selected):
    files = combined_files(root, plan)
    files.extend(reports(root/'mapping', plan['mapper'], selected))
    checkpoints.save(root, 'combined', files, combined_data(plan, selected))


def restore_combined(root, plan, selected):
    source = checkpoints.source_for(root, plan)
    marker = checkpoints.load(source, 'combined')
    if marker is None:
        return False
    require(marker['data'] == combined_data(plan, selected)
            and all(p.startswith('mapping/') for p in marker['files'])
            and all(str(p.relative_to(root)) in marker['files'] for p in combined_files(root, plan)),
            'Общий BAM относится к другому набору прочтений или неполон')
    checkpoints.restore(source, root, marker)
    print('Восстановлен проверенный общий BAM. Картирование и слияние пропущены.', flush=True)
    return True
