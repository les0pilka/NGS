"""Discover interrupted full cycles and confirm a frozen continuation under the project lock."""
import argparse
from pathlib import Path
import sys
from uuid import UUID

from . import NGSME_VERSION, checkpoints, gem3_index, genome_plan, mapme_groups
from .calling import signature
from .io import atomic, digest, encoded, read_json
from .validation import require
from .writer import History, uid


def _inputs(plan):
    paths = set(plan['signatures'])
    qc = plan.get('qc', {})
    for name in (qc.get('metadata', {}).get('adapter_fasta'), qc.get('config'),
                 plan.get('profile', {}).get('mapq_model'), plan.get('calling_options', {}).get('model_path')):
        if name:
            path = Path(name)
            if path.is_dir():
                paths.update(str(p) for p in path.rglob('*') if p.is_file())
            else:
                paths.add(str(path))
    for name in [plan.get('conda'), *(tool.get('executable') for tool in plan['tools'].values())]:
        if name and Path(name).is_absolute() and Path(name).is_file():
            paths.add(str(name))
    return sorted(paths)


def _signatures(plan):
    for name, expected in plan['signatures'].items():
        require(Path(name).is_file() and signature(name) == expected, f'Исходный файл изменён или недоступен: {name}')


def enable(plan):
    """Bind even the inputs of steps which have not started when the process exits."""
    _signatures(plan)
    plan.update(resume_schema=checkpoints.SCHEMA,
                resume_inputs={name: checkpoints.fingerprint(name) for name in _inputs(plan)})
    _signatures(plan)


def _state(history):
    # Listing and preview are read-only, including when the last append was torn.
    file = history.path
    if file.is_file() and file.stat().st_size:
        with file.open('rb') as stream:
            stream.seek(-1, 2)
            if stream.read() != b'\n':
                stream.seek(0)
                count = sum(line.endswith(b'\n') for line in stream)
                return history.read(through=count)[0], True
    return history.read()[0], False


def _completed(history, state):
    done = {e['run_id'] for e in state.events.values()
            if e['event_type'] == 'run.finished' and e['payload']['status'] == 'succeeded'}
    # A power cut after the atomic rename into Results must not publish a duplicate.
    done.update(rid for rid in state.runs if (history.root/'Results'/rid).exists())
    cycles = {rid: event['payload']['settings'].get('cycle_id', rid) for rid, event in state.runs.items()}
    closed = {cycles[rid] for rid in done}
    return {rid for rid, group in cycles.items() if group in closed}


def _source(history, state, rid, done):
    require(rid in state.runs and str(UUID(rid)) == rid, 'Запуск с таким ID не найден в проекте')
    require(rid not in done, 'Цикл уже завершён или результаты опубликованы. Проверьте каталог Results.')
    settings = state.runs[rid]['payload']['settings']
    require(settings.get('route_version') == genome_plan.ROUTE, 'Выбранный запуск не относится к полному циклу')
    source = history.root/'runs'/rid
    path = source/'genome-plan.json'
    require(path.is_file() and path.resolve() == path and settings.get('plan_sha256') == digest(path),
            f'План запуска {rid} отсутствует или изменён')
    plan = read_json(path)
    require(checkpoints.enabled(plan) and plan.get('ngsme_version') == NGSME_VERSION
            and plan.get('route_version') == genome_plan.ROUTE and plan.get('plan_id') == settings.get('plan_id')
            and plan.get('project') == str(history.root) and isinstance(plan.get('resume_inputs'), dict),
            f'Продолжение доступно для полного цикла, начатого в NGSMe {NGSME_VERSION}')
    return source, plan


def _candidates(history, state):
    done = _completed(history, state)
    seen = set()
    for rid in reversed(state.runs):
        settings = state.runs[rid]['payload']['settings']
        group = settings.get('cycle_id', rid)
        if group in seen or rid in done or settings.get('route_version') != genome_plan.ROUTE:
            continue
        try:
            item = _source(history, state, rid, done)
            seen.add(group)
            yield item
        except (ValueError, OSError, RuntimeError):
            continue


_STAGES = {'combined': 'общий BAM', 'qc.markduplicates': 'MarkDuplicates',
           'qc.bqsr.train': 'таблица BQSR', 'qc.bqsr.apply': 'ApplyBQSR', 'qc.qualimap': 'Qualimap',
           'calling': 'коллинг', 'qc.multiqc': 'MultiQC', 'qc.interpret_alignment': 'анализ качества BAM'}


def _progress(source, plan):
    # A second interruption can occur while attaching previously verified files.
    # Count durable work, independent of how many child BAMs have been retired.
    names = set(checkpoints.keys(source, ''))
    jobs = {job['id'] for job in plan['jobs']}
    ready = {gid for gid in jobs if 'qc.'+gid in names}
    partial = sum(phase+'.'+gid in names for gid in jobs-ready for phase in ('raw', 'trim', 'post'))
    mapped = {gid for gid in jobs if 'lane.'+gid in names}
    if 'combined' in names:
        mapped = jobs
    elif 'mapme_group_size' in plan:
        journal = source/'mapping'/mapme_groups.JOURNAL
        if journal.is_file() and journal.resolve() == journal:
            for group in read_json(journal)['groups']:
                if group['status'] == 'completed':
                    mapped.update(group['lanes'])
    else:
        for key in names:
            if key.startswith('merge.'):
                mapped.update(checkpoints.describe(source, key)['data']['datasets'])
    return dict(prepared=len(ready), partial=partial, mapped=len(mapped),
                index=bool('mapper-index' in names or 'gem3-index' in names or plan.get('gem3_index')),
                stages=[key for key in _STAGES if key in names])


def _rank(info):
    return (len(info['stages']), info['mapped'], info['index'], info['prepared'], info['partial'])


def _best(source, plan):
    current = _progress(source, plan)
    previous = plan.get('resume_progress')
    if previous and _rank(previous) > _rank(current):
        return plan['resume_checkpoint_run'], previous
    return source.name, current


def progress(source, plan):
    _, info = _best(source, plan)
    total = len(plan['jobs'])
    parts = [f"Подготовлено дорожек {info['prepared']}/{total}", f"картировано {info['mapped']}/{total}"]
    if info['index'] and 'combined' not in info['stages']:
        parts.append('индекс ' + ('GEM3' if plan['mapper']=='gem3-mapper' else plan['mapper']))
    if info['stages']:
        parts.append(_STAGES[info['stages'][-1]])
    return ' · '.join(parts)


def preview(plan):
    info, total = plan['resume_progress'], len(plan['jobs'])
    print('Сохранённый план ·', plan['trimmer'], '→', plan['mapper'], '→', plan['caller'])
    print('Референс ·', plan['inputs']['reference'])
    if info['prepared'] == total:
        print('Все дорожки подготовлены. FastQC и триммирование повторно не запускаются.')
    else:
        print(f"Осталось подготовить дорожек · {total-info['prepared']}. Готовые отчёты и прочтения будут проверены.")
    if 'combined' in info['stages']:
        print('Общий BAM готов. Индексирование, картирование и слияние пропускаются.')
        print('Последний сохранённый этап ·', _STAGES[info['stages'][-1]])
    elif info['mapped'] == total:
        print('Все дорожки картированы. Осталось завершить объединение и проверку BAM.')
    else:
        print(f"Осталось картировать дорожек · {total-info['mapped']}. Перед картированием NGSMe проверит ресурсы.")
        if plan.get('gem3_index'):
            print('Готовый индекс GEM3 ·', plan['gem3_index'])
    print('Программа сверит файлы по SHA-256. При несовпадении продолжение остановится.')


def listing(project, ids=False):
    history = History(project)
    state, torn = _state(history)
    status = {e['run_id']: e['payload']['status'] for e in state.events.values() if e['event_type'] == 'run.finished'}
    labels = {'cancelled': 'отменён', 'failed': 'ошибка', 'partial': 'не завершён'}
    count = 0
    for source, plan in _candidates(history, state):
        count += 1
        rid = source.name
        if ids:
            print(rid)
        else:
            label = labels.get(status.get(rid), 'без записи о завершении')
            try:
                details = progress(source, plan)
            except (OSError, ValueError, TypeError, KeyError, RuntimeError):
                details = 'Не удалось проверить контрольные точки'
            print(f"{count}. {rid} · {state.runs[rid]['recorded_at']} · {plan['sample_id']} · {label} · {details}")
    if torn and not ids:
        print('Последняя запись истории оборвана. При подтверждении будет сохранена резервная копия.')
    if not count and not ids:
        print(f'Нет незавершённых полных циклов с совместимым планом NGSMe {NGSME_VERSION}.')


def _draft(history, state, source, original, plan_id):
    # WSL can assign a different device number after a reboot. Capture fresh
    # stat signatures but authorize them only after SHA-256 validation under lock.
    signatures = {}
    for name in original['signatures']:
        require(Path(name).is_file() and Path(name).stat().st_size == original['resume_inputs'][name]['bytes'],
                f'Исходный файл изменён или недоступен: {name}')
        signatures[name] = signature(name)
    genome_plan.validate_mapper_version(original)
    cycle_id = original.get('cycle_id', source.name)
    checkpoint_run, progress = _best(source, original)
    plan = dict(original, plan_id=plan_id, cycle_id=cycle_id, resume_from=source.name, signatures=signatures,
                resume_after_seq=len(state.events), resume_checkpoint_run=checkpoint_run, resume_progress=progress)
    if checkpoint_run != source.name:
        source, prior = _source(history, state, checkpoint_run, _completed(history, state))
        require(prior.get('cycle_id', source.name) == cycle_id and prior['resume_inputs'] == plan['resume_inputs'],
                'Контрольные точки относятся к другому полному циклу')
    plan['resume_source_sha256'] = digest(source/'genome-plan.json')
    if plan['mapper'] == 'gem3-mapper' and progress['mapped'] < len(plan['jobs']):
        if plan.get('gem3_index'):
            plan['gem3_index_signature'] = signature(plan['gem3_index'])
            require(plan['gem3_index_signature'][2] == plan['gem3_index_bytes'], 'Изменён размер индекса GEM3')
            gem3_index.check_source(plan)
        else:
            marker = checkpoints.describe(source, 'gem3-index')
            if marker:
                # gem3_index.link checks content, reference and both executables before use.
                relative = 'mapping/reference/work/index/reference.gem'
                index = source/relative
                sidecar = index.with_suffix('.gem.json')
                require(set(marker['files']) == {relative, relative+'.json'} and
                        index.resolve() == index and sidecar.resolve() == sidecar and
                        checkpoints.fingerprint(sidecar) == marker['files'][relative+'.json'],
                        'Изменён паспорт индекса GEM3')
                meta = read_json(sidecar)
                require(index.is_file() and meta['index_bytes'] == index.stat().st_size and
                        meta['index_sha256'] == marker['files'][relative]['sha256'], 'Изменён индекс GEM3')
                plan.update(gem3_index=str(index), gem3_index_bytes=meta['index_bytes'],
                            gem3_index_signature=signature(index), gem3_index_manifest=meta)
    return plan


def prepare(project, run_id, output):
    history = History(project)
    state, torn = _state(history)
    if run_id == 'latest':
        selected = next(_candidates(history, state), None)
        require(selected, f'Нет прерванных полных циклов NGSMe {NGSME_VERSION} для продолжения')
        source, original = selected
    else:
        source, original = _source(history, state, run_id, _completed(history, state))
        cycle_id = original.get('cycle_id', run_id)
        for latest, candidate in _candidates(history, state):
            if candidate.get('cycle_id', latest.name) == cycle_id:
                require(latest == source, f'Этот цикл уже продолжали. Для сохранения прогресса укажите --resume {latest.name}')
                break
    plan = _draft(history, state, source, original, uid())
    require(not Path(output).exists(), 'Файл плана продолжения уже существует')
    atomic(output, encoded(plan, True))
    print(f"Продолжение полного цикла {source.name} · {progress(source, plan)}")
    if plan['resume_checkpoint_run'] != source.name:
        print('Завершённые этапы сохранены в', plan['resume_checkpoint_run'])
    print('Готовые этапы будут проверены и пропущены. Прерванная операция будет выполнена заново.')
    if torn:
        print('Последняя запись истории оборвана. При подтверждении будет сохранена резервная копия.')
    return plan


def validate_start(history, plan, run_id):
    """Called by the session bridge only after the project lock has been acquired."""
    require(run_id and run_id == plan.get('resume_from'), 'ID продолжения не совпадает с подтверждённым планом')
    state, torn = _state(history)
    source, original = _source(history, state, run_id, _completed(history, state))
    expected = _draft(history, state, source, original, plan['plan_id'])
    require(encoded(expected) == encoded(plan) and plan['plan_id'] != original['plan_id'],
            'История или план продолжения изменились. Повторите выбор запуска.')
    print('Проверка исходных файлов и программ по SHA-256…', file=sys.stderr, flush=True)
    inputs = plan['resume_inputs']
    require(sorted(inputs) == _inputs(plan), 'Изменился состав входных файлов или программ')
    for name, record in inputs.items():
        require(checkpoints.fingerprint(name) == record, f'Содержимое исходного файла или программы изменилось: {name}')
    _signatures(plan)
    if torn:
        require(not (history.root/'recovery').is_symlink(), 'Недопустимая ссылка на каталог восстановления истории')
        history.recover_tail()
        print('Сохранена копия оборванной истории в', history.root/'recovery', file=sys.stderr)
    if run_id not in state.closed_runs:
        unfinished = [s for s, e in state.steps.items() if e['run_id'] == run_id and s not in state.finished]
        history.emit('run.finished', dict(status='failed', selected_artifact_ids=[], unfinished_step_ids=unfinished,
                     summary='Запуск завершился аварийно. Подтверждено продолжение с контрольных точек.',
                     extensions={'ngsme.interrupted': True}), run_id=run_id)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='command', required=True)
    show = commands.add_parser('list')
    show.add_argument('--ids', action='store_true')
    start = commands.add_parser('prepare')
    start.add_argument('--run-id', required=True)
    start.add_argument('--output', type=Path, required=True)
    for command in (show, start):
        command.add_argument('--project', type=Path, required=True)
    args = parser.parse_args()
    try:
        require(args.project.is_dir(), 'Проект недоступен')
        if args.command == 'list':
            listing(args.project, args.ids)
        else:
            prepare(args.project, args.run_id, args.output)
    except (OSError, ValueError, KeyError, TypeError, RuntimeError) as error:
        print('Не удалось продолжить полный цикл:', error, file=sys.stderr)
        return 1
    return 0


if __name__ == '__main__':
    sys.exit(main())
