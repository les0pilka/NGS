"""Independent Draft 2020-12 validation of analyzer results and history files.

Development dependency: jsonschema>=4.18. No schema/network downloads. Run after
the ordinary tests; passing this is a structural check, not biological validation.
"""
import argparse
import json
from pathlib import Path

from jsonschema import Draft202012Validator, FormatChecker
from referencing import Registry, Resource


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('paths', nargs='+', type=Path, help='analysis.json or project_history.jsonl')
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    schemas = [json.loads(p.read_text('utf-8')) for p in (root / 'ngsme_history').glob('*.schema.json')]
    registry = Registry().with_resources((s['$id'], Resource.from_contents(s)) for s in schemas)
    validators = {}
    for s in schemas:
        Draft202012Validator.check_schema(s)
        validators[s['$id']] = Draft202012Validator(s, registry=registry, format_checker=FormatChecker())
    count = 0
    for path in args.paths:
        if path.suffix == '.jsonl':
            raw = path.read_bytes()
            if not raw.endswith(b'\n'):
                raise ValueError('Missing final LF: ' + str(path))
            for line in raw.splitlines():
                value = json.loads(line)
                validators['urn:ngsme:history-event:1.0.0'].validate(value)
                count += 1
        else:
            value=json.loads(path.read_text('utf-8'))
            schema='urn:ngsme:run-plan:1.0.0' if value.get('route_version')=='reads_preparation.v1' else 'urn:ngsme:analysis-result:1.0.0'
            validators[schema].validate(value)
            count += 1
    print(f'PASS: {count} documents/events conform to bundled JSON schemas.')
    print('This is a structural check, not an NGS or downstream benchmark.')


if __name__ == '__main__':
    main()
