"""One safe semantic renderer for saved analysis and comparison results."""
import os
import re
import shutil
import sys
import textwrap

LABELS = {'positive': ('НОРМА', 32), 'negative': ('ПРОБЛЕМА', 31),
          'ambiguous': ('НЕОДНОЗНАЧНО', 33), 'info': ('ИНФОРМАЦИЯ', 34),
          'missing': ('НЕТ ДАННЫХ', 34)}
NAMES = {'basic': 'Общие сведения', 'quality': 'Качество по позициям', 'tile': 'Качество по тайлам',
         'sequence_quality': 'Среднее качество прочтений', 'base_content': 'Нуклеотидный состав',
         'gc': 'GC-состав', 'n_content': 'Неопределённые основания N', 'length': 'Длины прочтений',
         'duplication': 'Дупликация', 'overrepresented': 'Избыточные последовательности',
         'adapter': 'Адаптеры', 'kmer': 'Kmer Content'}


def clean_text(text):
    return ''.join(c if c in '\n\t' or ord(c) >= 32 and not 127 <= ord(c) < 160 else '?' for c in str(text)).replace('\r', '')


def summary_lines(result):
    """Return assessment/text pairs; all judgments come from the saved object."""
    if result['result_type'] == 'qc.comparison':
        block = result['extensions']['ngsme.comparison']
        lines = [('info', result['title']), ('info', block['relationship']['description'])]
        for m in block['metrics']:
            before = 'недоступно' if m['before'] is None else str(m['before'])
            after = 'недоступно' if m['after'] is None else str(m['after'])
            lines.append((m['assessment'], f"{m['name']} ({m['scope']}) — {before} → {after} {m['unit']}; {m['interpretation']}"))
        for g in block['goals']:
            lines.append(('ambiguous' if g['outcome'] != 'signal_not_detected' else 'positive',g['read']+' '+g['operation']+': '+g['explanation']))
        return lines + [('info', 'ИТОГ СРАВНЕНИЯ'), ('info', result['summary'])]
    findings = {f['finding_id']: f for f in result['findings']}
    rank = {'info': 0, 'positive': 1, 'ambiguous': 2, 'negative': 3}
    lines = [('info', result['title'])]
    for m in result['module_assessments']:
        fs = [findings[i] for i in m['finding_ids'] if i in findings]
        f = max(fs, key=lambda f: rank[f['assessment']], default=None)
        assessment = 'missing' if m['availability'] != 'present' else f['assessment'] if f else 'info'
        observation = f['observation'] if f else m['summary']
        lines.append((assessment, f"{NAMES.get(m['module_key'], m['name'])} — {m['read']}: {observation}"))
    plan = result['preprocessing_plan']
    lines.append(('info', 'РЕКОМЕНДАЦИЯ ПО ОБРАБОТКЕ'))
    if plan['decision'] == 'NOT_INDICATED':
        lines.append(('info', '[NOT_INDICATED] Существенных показаний к обработке не обнаружено.'))
    else:
        lines.append(('info', f"{plan['decision']} — {plan['rationale']}"))
    for action in plan['actions']:
        if action['disposition'] == 'not_indicated' or action['type'] == 'NO_ACTION': continue
        lines.append(('ambiguous' if action['disposition'] in ('consider', 'blocked') else 'info',
                      f"{action['type']} ({'/'.join(action['target_reads'])}): {action['disposition']} — {action['rationale']}"))
        for p in action['parameters']:
            lines.append(('info', f"Предварительный параметр: {p['name']}={p['value']}; {p['rationale']}"))
        lines.extend(('ambiguous', 'Не хватает: ' + b) for b in action['blockers'])
    lines.append(('info', 'Готовность к запуску: ' + {'ready': 'готов', 'caution': 'требуется уточнение; см. операции', 'blocked': 'заблокирован'}[plan['pipeline_readiness']]))
    if result['educational_experiments']:
        lines.append(('info', 'Учебные предложения сохранены отдельно. Это не необходимое улучшение и не доказанный оптимум.'))
    variants=result.get('extensions',{}).get('ngsme.legacy',{}).get('variant_plan')
    if variants:
        ready=variants['status']=='ready'
        lines.append(('info' if ready else 'ambiguous','План вариантов: '+('ГОТОВ ('+str(len(variants.get('variants',[])))+')' if ready else 'ЗАБЛОКИРОВАН')))
        lines.extend(('ambiguous',str(x)) for x in variants.get('blocked_reasons',[]))
    lines.append(('info', 'Подробные объяснения, ограничения и графики сохранены отдельно.'))
    return lines


def render(result, detail='summary', color='never', tty=False, width=None):
    enabled = 'NO_COLOR' not in os.environ and (color == 'always' or color == 'auto' and tty)
    if detail == 'full' and result['result_type'] == 'fastqc.analysis':
        from .reporting import explained_text
        return explained_text(result, 'full', color, tty)
    lines = summary_lines(result)
    if detail == 'full':
        lines += [('info', b['text']) for b in sorted(result['narrative_blocks'], key=lambda b: b['order'])]
        lines += [('info', x) for x in result['limitations']]
    output = []
    for assessment, text in lines:
        label, code = LABELS[assessment]
        plain = f'{label}: {clean_text(text)}'
        pieces = textwrap.wrap(plain, width=max(20, width), replace_whitespace=False) if width else [plain]
        output.extend(f'\033[{code}m{p}\033[0m' if enabled else p for p in pieces)
    return '\n'.join(output) + '\n'


def window_report_rows(result, detail, width, color):
    from ngsme_history.wizard_window import rows, safe_line
    palette = {label: code for label, code in LABELS.values()}
    palette['ПОЛОЖИТЕЛЬНО'] = 32
    for raw in render(result, detail, 'never').splitlines():
        # Apply trusted label colors after treating the report as plain text.
        line = safe_line(raw)
        label = line.split(']', 1)[0][1:] if line.startswith('[') else line.partition(':')[0]
        code = palette.get(label) if color else None
        for piece in textwrap.wrap(line, width) or ['']:
            for part in rows(piece, width):
                yield code, part


def display_in_window(result, detail, color):
    # Only the embedded NGSMe viewer needs the host's frame and input editor.
    from ngsme_history.wizard_window import WindowResized, WizardWindow
    window = WizardWindow('FastQC Analyzer')
    enabled = 'NO_COLOR' not in os.environ and color != 'never'
    layout = None
    page = 0
    with window.input_mode():
        while True:
            try:
                width, height = window.size()
            except EOFError:
                return
            capacity = max(1, height - 14)
            if layout != (width, detail):
                body = list(window_report_rows(result, detail, width, enabled))
                layout = width, detail
            total = max(1, (len(body) + capacity - 1) // capacity)
            page = min(page, total - 1)
            mode = 'Подробно' if detail == 'full' else 'Кратко'
            window.line(10, f'FastQC Analyzer · {mode} · Страница {page+1}/{total}', width)
            for offset in range(capacity):
                index = page * capacity + offset
                code, value = body[index] if index < len(body) else (None, '')
                if code:
                    sys.stdout.write(f'\033[{code}m')
                window.line(11 + offset, value, width)
                if code:
                    sys.stdout.write('\033[0m')
            window.line(height-2, 'Enter/д →   н ←   п подробно   к кратко   0 закрыть', width)
            try:
                answer = window.edit(height-1, width).strip().lower()
            except WindowResized:
                continue
            except EOFError:
                return
            if answer in ('0', 'q'):
                return
            if answer in ('п', 'к'):
                detail, page = ('full' if answer == 'п' else 'summary'), 0
            elif answer in ('н', '<'):
                page = max(0, page-1)
            elif answer in ('', 'д', '>'):
                page = min(total-1, page+1)


def display(result, detail='summary', color='auto', pager=False, window=False):
    terminal = sys.stdout.isatty()
    if window and terminal and sys.stdin.isatty():
        return display_in_window(result, detail, color)
    size = shutil.get_terminal_size((80, 24))
    if not pager or not terminal or not sys.stdin.isatty():
        sys.stdout.write(render(result, detail, color, terminal))
        return
    # Render against the final terminal, not an intermediate pipe. Never clear a
    # report without explicit navigation. The user can return to earlier pages.
    while True:
        text = render(result, detail, color, True, max(20, size.columns - 4))
        # Full text is wrapped while preserving only renderer-owned color tokens.
        lines = text.splitlines()
        if detail == 'full':
            plain = render(result, 'full', 'never', True)
            lines = [x for line in plain.splitlines() for x in (textwrap.wrap(line, max(20, size.columns-4)) or [''])]
        capacity, page = max(5, size.lines - 4), 0
        total = max(1, (len(lines) + capacity - 1)//capacity)
        while True:
            sys.stdout.write('\033[2J\033[H')
            sys.stdout.write('\n'.join(lines[page*capacity:(page+1)*capacity]))
            sys.stdout.write(f'\n\nСтраница {page+1}/{total}. Enter/д — далее; н — назад; п — подробно; к — кратко; 0 — закрыть: ')
            sys.stdout.flush()
            answer = sys.stdin.readline()
            if not answer: return
            answer = answer.strip().lower()
            if answer == '0': return
            if answer in ('п', 'к'):
                detail = 'full' if answer == 'п' else 'summary'; break
            if answer == 'н': page = max(0, page - 1)
            else: page = min(total-1, page+1)
