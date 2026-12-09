"""Strict validator for the two bundled contracts (not a general JSON Schema library).

Implements every keyword used by these frozen schemas, resolves only bundled URNs.
No network, optional dependencies or interpretation of scientific measurements.
"""
import json
import math
import re
from datetime import datetime
from importlib.resources import files
from urllib.parse import urlparse


class HistoryError(ValueError):
    pass


def require(condition, message):
    if not condition:
        raise HistoryError(message)


def clean(value):
    if isinstance(value, str):
        require(all(ord(c) >= 32 or c in '\n\r\t' for c in value) and '\x7f' not in value
                and not any(128 <= ord(c) < 160 for c in value), 'Control/ANSI in stored text')
    elif isinstance(value, float):
        require(math.isfinite(value), 'Non-finite number')
    elif isinstance(value, dict):
        for k, v in value.items():
            clean(k)
            clean(v)
    elif isinstance(value, list):
        for v in value:
            clean(v)


def loads(data):
    def pairs(items):
        result = {}
        for k, v in items:
            require(k not in result, 'Duplicate JSON key: ' + k)
            result[k] = v
        return result
    try:
        value = json.loads(data, object_pairs_hook=pairs,
                           parse_constant=lambda s: (_ for _ in ()).throw(HistoryError(s)))
        clean(value)
        return value
    except (ValueError, UnicodeError, RecursionError) as e:
        raise HistoryError(str(e)) from e


SCHEMAS = {name: json.loads(files('ngsme_history').joinpath(name + '.schema.json').read_text('utf-8'))
           for name in ('analysis-result', 'history-event', 'qc-comparison', 'run-plan')}
REGISTRY = {s['$id']: s for s in SCHEMAS.values()}


def _check(value, schema, root, path='$'):
    if '$ref' in schema:
        uri, _, pointer = schema['$ref'].partition('#')
        base = REGISTRY[uri] if uri else root
        target = base
        for part in pointer.strip('/').split('/') if pointer else []:
            target = target[part.replace('~1', '/').replace('~0', '~')]
        return _check(value, target, base, path)
    def matches(s):
        try:
            _check(value, s, root, path)
            return True
        except HistoryError:
            return False
    for key in ('anyOf', 'oneOf'):
        if key in schema:
            count = sum(matches(s) for s in schema[key])
            require(count == 1 if key == 'oneOf' else count >= 1, path + ': ' + key)
    for child in schema.get('allOf', []):
        _check(value, child, root, path)
    if 'if' in schema and matches(schema['if']):
        _check(value, schema.get('then', {}), root, path)
    types = schema.get('type', [])
    types = [types] if isinstance(types, str) else types
    valid = {'object': isinstance(value, dict), 'array': isinstance(value, list),
             'string': isinstance(value, str), 'null': value is None,
             'number': type(value) in (int, float), 'integer': type(value) is int,
             'boolean': type(value) is bool}
    require(not types or any(valid[t] for t in types), path + ': invalid type')
    if 'const' in schema:
        require(value == schema['const'], path + ': unsupported constant/version')
    if 'enum' in schema:
        require(value in schema['enum'], path + ': invalid enum')
    if isinstance(value, dict):
        require(set(schema.get('required', [])) <= value.keys(), path + ': missing required fields')
        properties = schema.get('properties', {})
        if schema.get('additionalProperties') is False:
            require(value.keys() <= properties.keys(), path + ': unknown fields')
        for key in value.keys() & properties.keys():
            _check(value[key], properties[key], root, path + '.' + key)
    elif isinstance(value, list):
        require(len(value) >= schema.get('minItems', 0), path + ': too few items')
        if schema.get('uniqueItems'):
            require(len({json.dumps(v, sort_keys=True) for v in value}) == len(value), path + ': duplicate items')
        for i, item in enumerate(value):
            _check(item, schema.get('items', {}), root, f'{path}[{i}]')
    elif isinstance(value, str):
        require(len(value) >= schema.get('minLength', 0), path + ': empty string')
        if 'pattern' in schema:
            require(re.search(schema['pattern'], value), path + ': pattern')
        if schema.get('format') == 'date-time':
            try:
                parsed = datetime.fromisoformat(value.replace('Z', '+00:00'))
                require(parsed.tzinfo is not None, path + ': timezone missing')
            except ValueError as e:
                raise HistoryError(path + ': timestamp') from e
        if schema.get('format') == 'uri':
            require(bool(urlparse(value).scheme), path + ': URI scheme missing')
    elif type(value) in (int, float) and 'minimum' in schema:
        require(value >= schema['minimum'], path + ': below minimum')


def validate(value, name):
    clean(value)
    _check(value, SCHEMAS[name], SCHEMAS[name])


def validate_result(result, artifacts=None, allow_unknown=False):
    validate(result, 'analysis-result')
    require(result['result_type'] in ('fastqc.analysis', 'qc.comparison') or allow_unknown, 'Unknown result_type')
    ids = {}
    for collection, field in (('metrics', 'metric_id'), ('findings', 'finding_id'),
                              ('figures', 'figure_id'), ('sources', 'source_id'), ('narrative_blocks', 'block_id')):
        ids[field] = {i[field] for i in result[collection]}
        require(len(ids[field]) == len(result[collection]), 'Duplicate ' + field)
    def walk(obj):
        if isinstance(obj, dict):
            for key, value in obj.items():
                if key == 'extensions':
                    continue  # Namespaced compatibility data has its own identifiers.
                target = {'metric_ids': 'metric_id', 'finding_ids': 'finding_id',
                          'reason_finding_ids': 'finding_id', 'figure_ids': 'figure_id', 'source_ids': 'source_id'}.get(key)
                if target:
                    require(set(value) <= ids[target], 'Unknown ' + key)
                if key in ('artifact_id', 'config_artifact_id') and value and artifacts is not None:
                    require(value in artifacts, 'Unknown artifact ' + value)
                if key == 'input_artifact_ids' and artifacts is not None:
                    require(set(value) <= artifacts.keys(), 'Unknown input artifact')
                walk(value)
            if obj.get('coordinate_system') == 'read_1based_inclusive':
                require(obj['start'] <= obj['end'], 'Reversed interval')
            if 'execution_ready' in obj and obj['execution_ready']:
                require(not obj.get('blockers'), 'Ready action with blockers')
                require(all(p['value'] is not None for p in obj.get('parameters', [])), 'Ready action with unresolved parameter')
        elif isinstance(obj, list):
            for value in obj:
                walk(value)
    walk(result)
    for f in result['findings']:
        require(f['evidence'] or f['evidence_strength'] == 'insufficient', 'Finding without evidence')
    for figure in result['figures']:
        require(figure['status'] != 'available' or figure['artifact_id'], 'Available figure without artifact')
    return result
