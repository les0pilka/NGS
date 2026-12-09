"""Serialisation and Russian terminal reporting from one structured result."""
from __future__ import annotations

import json
import os
import tempfile
from pathlib import Path

from .errors import OutputError


def json_text(result):
    return json.dumps(result, ensure_ascii=False, indent=2, sort_keys=True, allow_nan=False) + "\n"


def atomic_write(path, text):
    path = Path(path)
    temporary = None
    try:
        path.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", newline="\n", dir=path.parent,
                                         prefix=f".{path.name}.", suffix=".tmp", delete=False) as stream:
            temporary = Path(stream.name)
            stream.write(text)
            stream.flush()
            os.fsync(stream.fileno())
        os.replace(temporary, path)
    except OSError as error:
        raise OutputError(f"Не удалось атомарно сохранить {path}: {error}") from error
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)


def _safe(value):
    # Reports and sample IDs are untrusted; never emit terminal control sequences.
    return "".join(char if char.isprintable() else " " for char in str(value))


def text_report(result, detail='full', color='never', tty=False):
    if result.get('result_type') == 'fastqc.analysis':
        return explained_text(result, detail, color, tty)
    lines = [f"FastQC Analyzer — {_safe(result['sample_id'])}", "",
             f"Итог: {_safe(result['summary'])} [{result['decision']}]", ""]
    if "variant_plan" in result:
        plan = result["variant_plan"]
        lines.append(f"План вариантов: ГОТОВ ({len(plan['variants'])})" if plan["status"] == "ready"
                     else "План вариантов: ЗАБЛОКИРОВАН; триммирование не запущено.")
        lines.append("")
    for side, read in result["reads"].items():
        lines.append(f"{side}: {read['decision']}")
    lines.extend(["", "Обнаружено:"])
    for finding in result["findings"]:
        lines.append(f"- {finding['side']} [{finding['code']}]: {_safe(finding['explanation'])}")
        # Keep text concise; full metrics, bins and sequences are in JSON.
        values = [f"{k}={_safe(v)}" for k, v in finding["values"].items() if isinstance(v, (str, int, float)) and not isinstance(v, bool)]
        if values:
            lines.append("  " + "; ".join(values[:4]))
    if not result["findings"]:
        lines.append("- Количественные признаки проблем не обнаружены в доступных модулях.")
    lines.extend(["", "Рекомендации:"])
    for i, recommendation in enumerate(result["recommendations"], 1):
        lines.append(f"{i}. {recommendation['side']} — {_safe(recommendation['summary'])} [{recommendation['type']}]")
        lines.append(f"   {_safe(recommendation['explanation'])}")
        for limit in recommendation["limitations"]:
            lines.append(f"   Ограничение: {_safe(limit)}")
    if result["missing_data"]:
        lines.extend(["", "Недостающие данные:"])
        for missing in result["missing_data"]:
            lines.append(f"- {missing['side']}: {_safe(missing['module'] or 'отчёт')} — {_safe(missing['reason'])}")
    if result["warnings"]:
        lines.extend(["", "Предупреждения:"])
        lines.extend(f"- {_safe(w)}" for w in result["warnings"])
    if "variant_plan" in result:
        plan = result["variant_plan"]
        lines.extend(["", f"Варианты триммирования ({plan['tool']}):"])
        for variant in plan["variants"]:
            p = variant["parameters"]
            window = f", окно {p['window_size']}" if plan['tool'] in ('fastp', 'trimmomatic') else ''
            lines.append(f"{variant['index']}. {variant['label']}: Q{p['quality_threshold']}{window}, "
                         f"минимум {p['minimum_length']} нт; адаптеры: {p['adapter_policy']}")
        lines.extend(f"- {_safe(s)}" for s in plan["blocked_reasons"] + plan["assumptions"])
    lines.extend(["", "Ограничения интерпретации:"])
    lines.extend(f"- {_safe(w)}" for w in result["analysis_context"]["limitations"])
    return "\n".join(lines) + "\n"


def explained_text(result, detail='full', color='never', tty=False):
    if detail == 'summary':
        from .rendering import render
        return render(result, detail, color, tty)
    enabled = 'NO_COLOR' not in os.environ and (color == 'always' or color == 'auto' and tty)
    labels = {'positive': ('ПОЛОЖИТЕЛЬНО', 32), 'negative': ('ПРОБЛЕМА', 31), 'ambiguous': ('НЕОДНОЗНАЧНО', 33), 'info': ('ИНФОРМАЦИЯ', 34)}
    def mark(value, absent=False):
        label, number = ('НЕТ ДАННЫХ', 34) if absent else labels[value]
        text = '[' + label + ']'
        return f'\x1b[{number}m{text}\x1b[0m' if enabled else text
    plan = result['preprocessing_plan']
    lines = [result['title'], '', f"Итог: {result['summary']} [{plan['decision']}]", f"Полнота: {result['completeness']}; готовность плана: {plan['pipeline_readiness']}.", '']
    findings = {f['finding_id']: f for f in result['findings']}
    if detail == 'full':
        for module in result['module_assessments']:
            finding = findings.get(next(iter(module['finding_ids']), None))
            lines += [f"{mark(finding['assessment'] if finding else 'info', module['availability'] != 'present')} {module['read']} — {module['name']} (FastQC: {module['fastqc_status'] or '—'})", module['summary']]
            for fid in module['finding_ids']:
                f = findings[fid]
                if fid != module['finding_ids'][0]:
                    lines += [f['observation'], f['interpretation']]
                lines += ['Альтернатива: ' + a for a in f['alternatives']]
                lines += ['Ограничение: ' + a for a in f['limitations']]
            lines.append('')
    lines += ['Предложение обработки (не факт выполнения):']
    for a in plan['actions']:
        lines += [f"- {a['type']} [{a['disposition']}]: {a['rationale']}"]
        for p in a['parameters']:
            lines.append(f"  {p['name']}={p['value']} {p['unit'] or ''}; {p['basis']}: {p['rationale']}")
        lines += ['  Блокировка: ' + x for x in a['blockers']]
    lines += ['', 'Учебные предложения (только отдельная ветка после выбора):']
    for exp in result['educational_experiments']:
        lines += ['- ' + exp['hypothesis'], '  Фактор: ' + exp['changed_factor'], '  ' + ' '.join(exp['constraints'])]
    if not result['educational_experiments']:
        lines += ['- Не запрошены либо нет применимого опыта для текущего заключения.']
    legacy = result['extensions']['ngsme.legacy']
    if 'variant_plan' in legacy:
        p = legacy['variant_plan']
        lines += ['', f"План вариантов: {'ГОТОВ (' + str(len(p['variants'])) + ')' if p['status'] == 'ready' else 'ЗАБЛОКИРОВАН; триммирование не запущено.'}"]
        for v in p['variants']:
            par = v['parameters']
            window = f", окно {par['window_size']}" if p['tool'] in ('fastp', 'trimmomatic') else ''
            lines.append(f"{v['index']}. {v['label']}: Q{par['quality_threshold']}{window}, минимум {par['minimum_length']} нт.")
        lines += p['blocked_reasons'] + p['assumptions']
    lines += ['', 'Ограничения:'] + ['- ' + x for x in result['limitations']]
    return '\n'.join(lines) + '\n'
