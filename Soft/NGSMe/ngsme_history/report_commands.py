"""Plain-text command appendix for the exact project history prefix used by a PDF."""
import shlex
from urllib.parse import urlsplit
from urllib.request import url2pathname

from .report_steps import shell_command
from .writer import masked_argv


def history_directory(root, location):
    if not location:
        return None
    if location.get('type') == 'project_relative':
        return str(root / location['path'])
    uri = urlsplit(location.get('uri', ''))
    if uri.scheme == 'file' and uri.netloc in ('', 'localhost'):
        return url2pathname(uri.path)
    return None


def command_text(record):
    pipeline = record.get('pipeline') or []
    if not pipeline or not all(isinstance(argv, list) and argv and
                               all(isinstance(v, str) for v in argv) for argv in pipeline):
        return None
    cmd = dict(record, pipeline=[masked_argv(argv) for argv in pipeline], cwd=None)
    # A failed spawn can leave the remaining planned pipeline members unstarted.
    if 'children' in record:
        launched = len(record['children'])
    elif 'exit_codes' in record:
        launched = len(record['exit_codes'])
    else:
        launched = len(pipeline)
    if not launched:
        return None
    if launched < len(pipeline):
        cmd.update(pipeline=cmd['pipeline'][:launched], stdout=None)
    rendered = shell_command(cmd, {})
    if record.get('cwd'):
        return 'cd -- ' + shlex.quote(str(record['cwd'])) + ' &&\n' + rendered
    return rendered


def appendix(model):
    snap = model['snapshot']
    lines = ['Журнал команд NGSMe', 'Проект · ' + model['name'],
             f"Снимок истории · {snap['last_seq']} · SHA-256 {snap['prefix_sha256']}",
             'В конвейерах знак | соединяет процессы. Перенаправления приведены по доступным записям.',
             'История сохраняет аргументы запуска. Содержимое потокового ввода и скриптов, переданных через stdin, в ней отсутствует.',
             'Приведённые вызовы могут ссылаться на уже удалённые промежуточные файлы.']
    count = 0
    def entry(label, cmd):
        nonlocal count
        text = command_text(cmd)
        if text is None:
            lines.append(label + ' · в журнале отсутствует подтверждённый запуск процесса.')
            return
        count += 1
        lines.extend(['', f'[{count}] ' + label, text])

    for run in model['runs']:
        lines.extend(['', 'Запуск ' + run['id'] + ' · ' + run['status']])
        monitor = run.get('monitoring') or {}
        steps = {step['id']: step for step in run['steps']}
        measured = run.get('commands', [])
        by_pid = {}
        covered = set()
        if measured:
            lines.append('Команды мониторинга в порядке запуска')
        for cmd in measured:
            numbers = [str(p['exit_code']) for p in cmd['children'] if p.get('exit_code') is not None]
            sid = cmd.get('step_id')
            stage = cmd.get('stage') or steps.get(sid, {}).get('key') or 'служебная операция'
            label = f"{stage} · {cmd.get('label') or 'процесс'}"
            if sid in steps:
                label += ' · событие ' + str(steps[sid]['seq'])
                covered.add(sid)
            if numbers:
                label += ' · коды завершения ' + ', '.join(numbers)
            entry(label, cmd)
            for proc in cmd['children']:
                by_pid[proc['key']] = count
        if not measured:
            lines.append('Журнал мониторинга недоступен. Далее приведены сведения из истории шагов.')
        notes = []
        for step in run['steps']:
            sid, key = step['id'], step['key']
            label = f"Событие {step['seq']} · {key}"
            if step['status'] in ('blocked','skipped'):
                status='выполнение заблокировано.' if step['status']=='blocked' else 'выполнение пропущено.'
                notes.append(label + ' · ' + status)
                continue
            driver = monitor.get('steps', {}).get(sid, {})
            pid = driver.get('process')
            if pid in by_pid:
                notes.append(label + ' · управляющий процесс в записи ' + str(by_pid[pid]) + '.')
            if sid in covered:
                continue
            legacy = run.get('historical_commands', {}).get(sid, [])
            if legacy:
                for cmd in legacy:
                    entry(label + ' · журнал инструмента · ' + cmd.get('label', ''), cmd)
            elif pid in by_pid:
                continue
            elif driver.get('driver'):
                entry(label + ' · управляющий процесс', dict(pipeline=[driver['driver']], cwd=driver.get('cwd')))
                if pid:
                    by_pid[pid] = count
            else:
                execution = step.get('execution') or {}
                argv = execution.get('argv')
                if argv and argv != [execution.get('tool_name'), key]:
                    entry(label + ' · запись execution', dict(pipeline=[argv], cwd=history_directory(
                        model['project'], execution.get('cwd'))))
                else:
                    notes.append(label + ' · отдельный запуск команды не указан.')
        if notes:
            lines.extend(['', 'Привязка к шагам истории', *notes])
        if run.get('warnings'):
            lines.extend(['', 'Ограничения источников', *run['warnings']])
    lines.extend(['', f'Всего записей команд · {count}', ''])
    return '\n'.join(lines).encode('utf-8'), count
