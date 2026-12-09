"""JSON-only stdout; diagnostics stderr. Commands never execute report content."""
import argparse
import sys
from pathlib import Path

from .io import encoded, read_json
from .report import render_project
from .validation import HistoryError, require
from .writer import History, artifact, uid


def parser():
    p = argparse.ArgumentParser(prog='ngsme-history')
    p.add_argument('--version', action='version', version='ngsme-history 1.0.0')
    sub = p.add_subparsers(dest='command', required=True)
    commands = ('init', 'append', 'run-start', 'branch-create', 'artifact-register', 'dataset-register',
                'step-start', 'step-finish', 'record-decision', 'run-finish', 'validate', 'snapshot', 'recover-tail', 'report')
    for name in commands:
        c = sub.add_parser(name)
        c.add_argument('--project', type=Path, required=True)
        if name in ('append', 'run-start', 'branch-create', 'artifact-register', 'dataset-register',
                    'step-start', 'step-finish', 'record-decision', 'run-finish'):
            c.add_argument('--request', type=Path, required=True, help='JSON event envelope without writer fields')
            c.add_argument('--allow-unknown-result', action='store_true', help='Explicitly retain an unknown result_type as opaque data')
        if name == 'step-finish':
            c.add_argument('--result', type=Path, help='Embed this exact full JSON result')
        if name in ('snapshot',):
            c.add_argument('--through', type=int)
        if name == 'validate':
            c.add_argument('--files', action='store_true')
        if name == 'report':
            c.add_argument('--snapshot', type=Path, required=True)
            c.add_argument('--run-id', required=True)
            c.add_argument('--branch-id', required=True)
            c.add_argument('--step-id', action='append', required=True)
            c.add_argument('--educational-branch-id', action='append', default=[])
            c.add_argument('--output', type=Path, required=True)
    return p


def main(argv=None):
    for stream in (sys.stdout, sys.stderr):
        if hasattr(stream, 'reconfigure'):
            stream.reconfigure(encoding='utf-8')
    args = parser().parse_args(argv)
    try:
        h = History(args.project)
        if args.command == 'init':
            result = h.init()
        elif args.command == 'validate':
            state, _, damage = h.read(verify=args.files, prefix=True)
            result = {'valid': damage is None, 'confirmed_seq': len(state.events), 'damage': damage,
                      'unfinished_step_ids': sorted(state.steps.keys() - state.finished.keys())}
            sys.stdout.write(encoded(result, True).decode())
            return 3 if damage else 0
        elif args.command == 'snapshot':
            result = h.snapshot(args.through)
        elif args.command == 'recover-tail':
            result = h.recover_tail()
        elif args.command == 'report':
            result = render_project(args.project, read_json(args.snapshot), args.run_id, args.branch_id,
                                    args.step_id, args.output, args.educational_branch_id)
        else:
            event = read_json(args.request)
            if args.allow_unknown_result:
                event.setdefault('extensions', {})['ngsme.allow_unknown_result'] = True
            types = {'run-start': 'run.started', 'branch-create': 'branch.created', 'artifact-register': 'artifact.registered',
                     'dataset-register': 'dataset.registered', 'step-start': 'step.started', 'step-finish': 'step.finished',
                     'record-decision': 'decision.recorded', 'run-finish': 'run.finished'}
            if args.command != 'append':
                require(event['event_type'] == types[args.command], 'Request event_type does not match command')
            if getattr(args, 'result', None):
                event['payload']['result'] = read_json(args.result)
            result = h.append(event)
        sys.stdout.write(encoded(result, True).decode())
        return 0
    except (HistoryError, OSError, KeyError, TypeError) as error:
        print('[ОШИБКА ЖУРНАЛИРОВАНИЯ] ' + str(error), file=sys.stderr)
        return 3
    except Exception as error:
        print('[ОШИБКА ВЫПОЛНЕНИЯ] ' + str(error), file=sys.stderr)
        return 4
