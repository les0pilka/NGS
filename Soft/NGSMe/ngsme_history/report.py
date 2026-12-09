"""Read-only Markdown consumer of a fixed history snapshot; no QC computation."""
import hashlib
import html
import re
from pathlib import Path
from urllib.parse import quote

from .io import atomic, encoded, local_path
from .validation import HistoryError, require
from .writer import History, verify_artifact


def plain(value):
    # Untrusted filenames, text, links and reports never become executable HTML.
    return re.sub(r'([\\`*_[\]<>])', r'\\\1', html.escape(str(value), quote=False))


def render_project(project, snapshot, run_id, branch_id, step_ids, output, educational_branches=()):
    history = History(project)
    state, raw, _ = history.read(through=snapshot['last_seq'])
    output = Path(output).resolve()
    protected = {history.path, history.lock}
    protected.update(local_path(history.root, a['location']['path']) for a in state.artifacts.values() if a['location']['type'] == 'project_relative')
    require(output not in protected and output.with_suffix('.source_manifest.json') not in protected, 'Report must not overwrite history or registered inputs')
    require(state.project == snapshot['project_id'] and hashlib.sha256(raw).hexdigest() == snapshot['prefix_sha256'], 'Snapshot mismatch')
    require(run_id in state.runs and branch_id in state.branches, 'Unknown report context')
    require(state.branches[branch_id]['payload']['kind'] == 'main', 'Select a main branch')
    allowed = {branch_id, *educational_branches}
    for b in allowed:
        require(b in state.branches and state.branches[b]['run_id'] == run_id, 'Report mixes runs')
    selected = set(step_ids)
    require(bool(selected), 'Explicit step IDs required; no latest-per-type selection')
    pending = list(selected)
    while pending:
        sid = pending.pop()
        require(sid in state.steps, 'Unknown report step')
        start = state.steps[sid]
        require(start['run_id'] == run_id and start['branch_id'] in allowed, 'Report mixes branches/runs')
        for dependency in start['payload']['depends_on_step_ids']:
            if dependency not in selected:
                selected.add(dependency)
                pending.append(dependency)
    lines = ['# NGSMe — раздел отчёта', '', 'Автоматически сформировано из зафиксированной истории; ручные проверки не подразумеваются.',
             '', f"Снимок: seq {snapshot['last_seq']}; SHA-256 `{snapshot['prefix_sha256']}`.", '']
    warnings = []
    used = set()
    for sid in sorted(selected, key=lambda x: state.steps[x]['seq']):
        start = state.steps[sid]
        end = state.finished.get(sid)
        lines += [f"## {plain(start['payload']['step_key'])} — {plain(sid)}", '',
                  'Ветка: ' + plain(state.branches[start['branch_id']]['payload']['kind']), '']
        used.update(start['payload']['input_artifact_ids'])
        if not end:
            lines += ['Незавершённая попытка; результат не считается успешным.', '']
            continue
        p = end['payload']
        used.update(a['artifact_id'] for a in p['output_artifacts'])
        lines += ['Статус исполнения: ' + p['status'] + '. ' + plain(p['reason']), '']
        execution = p['execution']
        if execution:
            lines += ['Фактически выполненный вызов (массив аргументов):', '',
                      '    ' + encoded(execution['argv']).decode().strip(), '',
                      'Версия инструмента: ' + plain(execution['tool_version'] or 'не установлена'), '']
        result = p['result']
        if result and result['result_type'] not in ('fastqc.analysis', 'qc.comparison'):
            lines += ['Неизвестный профиль результата сохранён без интерпретации: ' + plain(result['result_type']), '']
        elif result:
            lines += [plain(result['summary']), '', 'Полнота: ' + result['completeness'], '']
            if result['result_type'] == 'qc.comparison':
                from fastqc_analyzer.rendering import render
                lines += [plain(render(result, 'summary')), '']
            if result['preprocessing_plan']:
                lines += ['Решение: `' + result['preprocessing_plan']['decision'] + '`.', '']
            for block in sorted(result['narrative_blocks'], key=lambda x: x['order']):
                lines += ['### ' + plain(block['title']), '', plain(block['text']), '']
            for figure in result['figures']:
                item = state.artifacts.get(figure['artifact_id'])
                if item and item['location']['type'] == 'project_relative' and figure['status'] == 'available':
                    used.add(item['artifact_id'])
                    path = local_path(history.root, item['location']['path'])
                    try:
                        verify_artifact(history.root, item)
                        import os
                        rel = Path(os.path.relpath(path, Path(output).resolve().parent)).as_posix()
                        lines += [f"![{plain(figure['alt_text'])}]({quote(rel, safe='/')})", '', plain(figure['caption']), '']
                    except (OSError, HistoryError) as e:
                        lines += ['Изображение недоступно: ' + plain(str(e)), '']
                else:
                    lines += ['Иллюстрация: ' + plain(figure['status'] + '; ' + '; '.join(figure['limitations'])), '']
            for source in result['sources']:
                lines += [plain(source['source_id'] + ': ' + source['title'] + ' — ' + source['uri']), '']
            decisions = [d for d in state.decisions.values() if d['payload']['proposal_event_id'] == end['event_id']]
            lines += ['Принятые решения: ' + (', '.join(plain(d['payload']['reason']) for d in decisions) or 'не зарегистрированы; планы остаются предложениями'), '']
    for aid in sorted(used):
        try:
            warnings.extend(verify_artifact(history.root, state.artifacts[aid]))
        except (HistoryError, OSError) as e:
            warnings.append(str(e))
    if warnings:
        lines += ['## Доступность материалов', ''] + ['- ' + plain(w) for w in warnings] + ['']
    manifest = dict(snapshot, run_id=run_id, main_branch_id=branch_id,
                    educational_branch_ids=list(educational_branches), step_ids=sorted(selected), artifact_ids=sorted(used), warnings=warnings)
    atomic(output, ('\n'.join(lines) + '\n').encode())
    atomic(Path(output).with_suffix('.source_manifest.json'), encoded(manifest, True))
    return manifest
