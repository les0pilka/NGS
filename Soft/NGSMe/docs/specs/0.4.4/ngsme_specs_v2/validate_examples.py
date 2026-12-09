#!/usr/bin/env python3
"""Validate the bundled contracts and synthetic example, not an NGS analysis.

Requires jsonschema >= 4.18 (and its referencing dependency).
This is a contract smoke test, not the production history validator/writer.
"""
from pathlib import Path
from copy import deepcopy
import hashlib
import json
import sys

try:
    from jsonschema import Draft202012Validator, FormatChecker
    from referencing import Registry, Resource
except ImportError:
    sys.exit('Install validation dependencies in your environment: python -m pip install "jsonschema>=4.18"')

ROOT = Path(__file__).resolve().parent

def reject_constant(value):
    raise ValueError('Non-finite JSON constant: ' + value)

def load(path):
    return json.loads(path.read_text(encoding='utf-8'), parse_constant=reject_constant)

def require(condition, message):
    if not condition:
        raise ValueError(message)

def no_ansi(value):
    if isinstance(value, str):
        require('\x1b' not in value, 'ANSI/control escape in stored text')
    elif isinstance(value, dict):
        for key, item in value.items():
            no_ansi(key)
            no_ansi(item)
    elif isinstance(value, list):
        for item in value:
            no_ansi(item)

schemas = [load(ROOT / 'schemas' / name) for name in (
    'analysis-result.schema.json', 'history-event.schema.json')]
for schema in schemas:
    Draft202012Validator.check_schema(schema)
registry = Registry().with_resources((s['$id'], Resource.from_contents(s)) for s in schemas)
validators = {s['$id']: Draft202012Validator(s, registry=registry, format_checker=FormatChecker()) for s in schemas}
rv = validators['urn:ngsme:analysis-result:1.0.0']
hv = validators['urn:ngsme:history-event:1.0.0']
result = load(ROOT / 'examples' / 'analysis.synthetic.json')
rv.validate(result)
no_ansi(result)
raw = (ROOT / 'examples' / 'project_history.synthetic.jsonl').read_bytes()
require(raw.endswith(b'\n'), 'Journal lacks final newline')
events = [json.loads(line, parse_constant=reject_constant) for line in raw.decode('utf-8').splitlines()]
known_artifacts = {}
started = set()
finished = set()
event_ids = set()
embedded = None

def register_artifact(artifact):
    aid = artifact['artifact_id']
    require(aid not in known_artifacts, 'Duplicate artifact ID: ' + aid)
    require(artifact['location']['type'] == 'project_relative', 'Example expects local artifacts')
    path = (ROOT / artifact['location']['path']).resolve()
    require(ROOT in path.parents, 'Artifact escapes example project root')
    require(path.is_file(), 'Missing example artifact: ' + str(path))
    require(path.stat().st_size == artifact['size_bytes'], 'Artifact size mismatch')
    require(hashlib.sha256(path.read_bytes()).hexdigest() == artifact['sha256'], 'Artifact SHA-256 mismatch')
    known_artifacts[aid] = artifact

for expected_seq, event in enumerate(events, 1):
    hv.validate(event)
    no_ansi(event)
    require(event['seq'] == expected_seq, 'Non-consecutive sequence')
    require(event['event_id'] not in event_ids, 'Duplicate event ID')
    event_ids.add(event['event_id'])
    payload = event['payload']
    if event['event_type'] == 'artifact.registered':
        register_artifact(payload['artifact'])
    elif event['event_type'] == 'step.started':
        require(event['step_id'] not in started, 'Duplicate step start')
        require(set(payload['input_artifact_ids']) <= set(known_artifacts), 'Unknown step input')
        started.add(event['step_id'])
    elif event['event_type'] == 'step.finished':
        require(event['step_id'] in started, 'Completion without start')
        require(event['step_id'] not in finished, 'Duplicate terminal event')
        finished.add(event['step_id'])
        for artifact in payload['output_artifacts']:
            register_artifact(artifact)
        embedded = payload['result']
    elif event['event_type'] == 'run.finished':
        require(set(payload['selected_artifact_ids']) <= set(known_artifacts), 'Unknown selected output')

require(embedded == result, 'Embedded result differs from JSON copy')
require(started == finished, 'Synthetic example leaves an unfinished step')
fids = {f['finding_id'] for f in result['findings']}
mids = {m['metric_id'] for m in result['metrics']}
sids = {s['source_id'] for s in result['sources']}
require(len(fids) == len(result['findings']), 'Duplicate finding IDs')
require(len(mids) == len(result['metrics']), 'Duplicate metric IDs')
for module in result['module_assessments']:
    require(set(module['finding_ids']) <= fids, 'Unknown module finding')
for finding in result['findings']:
    require(set(finding['metric_ids']) <= mids, 'Unknown metric reference')
    require(set(finding['source_ids']) <= sids, 'Unknown source reference')
    for evidence in finding['evidence']:
        require(evidence['artifact_id'] in known_artifacts, 'Unknown evidence artifact')
        if evidence['region'] is not None:
            require(evidence['region']['start'] <= evidence['region']['end'], 'Invalid coordinate interval')
for block in result['narrative_blocks']:
    require(set(block['finding_ids']) <= fids, 'Unknown narrative finding')
for action in result['preprocessing_plan']['actions']:
    require(set(action['reason_finding_ids']) <= fids, 'Unknown action finding')

# Small negative tests for the contracts, not biological recommendation tests.
negative_count = 0
bad = deepcopy(result)
bad['preprocessing_plan']['decision'] = 'TRIM_ALWAYS'
require(not rv.is_valid(bad), 'Invalid decision unexpectedly accepted')
negative_count += 1
bad = deepcopy(events[0])
del bad['event_id']
require(not hv.is_valid(bad), 'Missing event_id unexpectedly accepted')
negative_count += 1
bad = deepcopy(events[3])
bad['payload']['artifact']['location']['path'] = '/etc/passwd'
require(not hv.is_valid(bad), 'Absolute project-relative path unexpectedly accepted')
negative_count += 1
bad = deepcopy(events[3])
bad['payload']['artifact']['location']['path'] = '../outside.txt'
require(not hv.is_valid(bad), 'Parent traversal unexpectedly accepted')
negative_count += 1
bad = deepcopy(result)
bad['summary'] = '\x1b[31mtext\x1b[0m'
try:
    no_ansi(bad)
except ValueError:
    negative_count += 1
else:
    raise ValueError('ANSI unexpectedly accepted by semantic check')
try:
    json.loads('{"value": NaN}', parse_constant=reject_constant)
except ValueError:
    negative_count += 1
else:
    raise ValueError('NaN unexpectedly accepted')

print('PASS: 2 JSON Schema definitions are valid.')
print('PASS: structured synthetic result and %d journal events validate.' % len(events))
print('PASS: %d example artifacts exist and their sizes/SHA-256 match.' % len(known_artifacts))
print('PASS: IDs, local references, lifecycle and embedded result copy agree.')
print('PASS: %d negative contract checks reject invalid inputs.' % negative_count)
print('NOTE: no real FastQC analysis, trimming, assembly or biological benchmark was performed.')
