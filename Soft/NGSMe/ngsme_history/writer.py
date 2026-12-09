"""Append-only lifecycle writer and semantic validator."""
from __future__ import annotations

import copy
import hashlib
import mimetypes
from datetime import datetime, timezone
from pathlib import Path
from uuid import uuid4

from .io import atomic, digest, encoded, local_path, locked, read_json
from .validation import HistoryError, loads, require, validate, validate_result

MAX_RECORD_BYTES = 64 * 1024 * 1024


def uid():
    return str(uuid4())


def now():
    return datetime.now(timezone.utc).isoformat(timespec='microseconds').replace('+00:00', 'Z')


def masked_argv(argv):
    secret_options = {'--password', '--passwd', '--token', '--access-token', '--api-key', '--secret',
                      'password', 'passwd', 'token', 'access_token', 'api_key', 'secret'}
    masked, hide_next = [], False
    for value in argv:
        if not isinstance(value,str):
            masked.append(value)
            continue
        key,separator,_=value.partition('=')
        if hide_next:
            masked.append('[REDACTED]')
            hide_next=False
        elif key.lower() in secret_options:
            masked.append(key+'=[REDACTED]' if separator else key)
            hide_next=not separator
        else:
            masked.append(value)
    return masked


def redact_execution(event):
    for field in ('execution', 'planned_execution'):
        execution=event.get('payload',{}).get(field)
        if isinstance(execution,dict) and isinstance(execution.get('argv'),list):
            execution['argv']=masked_argv(execution['argv'])


def artifact(root, path, *, kind='file', producer=None, artifact_id=None, hash_file=True, description=''):
    root, path = Path(root).resolve(), Path(path).resolve()
    require(path.is_file(), 'Artifact missing: ' + str(path))
    relative = path.relative_to(root).as_posix() if root in path.parents else None
    return {'artifact_id': artifact_id or uid(), 'kind': kind,
            'location': {'type': 'project_relative', 'path': relative} if relative else {'type': 'external', 'uri': path.as_uri()},
            'media_type': mimetypes.guess_type(path.name)[0] or 'application/octet-stream',
            'producer_step_id': producer, 'size_bytes': path.stat().st_size,
            'sha256': digest(path) if hash_file else None,
            'availability': 'available' if relative else 'external', 'description': description,
            'extensions': {} if hash_file else {'ngsme.hash_limitation': 'FASTQ not cryptographically verified; size is not identity'}}


def verify_artifact(root, item):
    if item['location']['type'] == 'external':
        return ['External artifact not fetched: ' + item['artifact_id']]
    p = local_path(root, item['location']['path'])
    if item['availability'] != 'available':
        return ['Unavailable artifact: ' + item['artifact_id']]
    require(p.is_file(), 'Artifact missing: ' + str(p))
    require(item['size_bytes'] == p.stat().st_size, 'Artifact size changed: ' + str(p))
    require(item['sha256'] is not None or item['kind'] == 'reads', 'Hash required for artifact: ' + str(p))
    if item['sha256']:
        require(digest(p) == item['sha256'], 'Artifact hash changed: ' + str(p))
    else:
        require(bool(item['extensions']), 'Missing hash needs explicit limitation')
        return ['Unhashed reads: ' + item['artifact_id']]
    return []


class State:
    def __init__(self):
        self.project = None
        self.events, self.runs, self.branches, self.datasets = {}, {}, {}, {}
        self.artifacts, self.steps, self.finished, self.closed_runs, self.decisions = {}, {}, {}, set(), {}

    def apply(self, e, root=None, verify=False, allow_unknown=False):
        validate(e, 'history-event')
        t, p, r, b, s = e['event_type'], e['payload'], e['run_id'], e['branch_id'], e['step_id']
        require(e['seq'] == len(self.events) + 1, 'Non-consecutive seq')
        require(e['event_id'] not in self.events, 'Duplicate event_id')
        if t == 'project.created':
            require(not self.events and r is None and b is None and s is None, 'Project must be first')
            self.project = e['project_id']
        else:
            require(self.project == e['project_id'], 'Wrong project_id')
            if t != 'run.started':
                require(r in self.runs and r not in self.closed_runs, 'Unknown/closed run')
            if b is not None and t != 'branch.created':
                require(b in self.branches and self.branches[b]['run_id'] == r, 'Unknown/cross-run branch')
        if t == 'run.started':
            require(r not in self.runs and b is None and s is None, 'Duplicate or invalid run')
            self.runs[r] = e
        elif t == 'branch.created':
            require(b and b not in self.branches and s is None, 'Duplicate/empty branch')
            parent = p['parent_branch_id']
            if p['kind'] == 'main':
                require(parent is None and p['proposal_id'] is None, 'Main branch cannot masquerade as education')
            else:
                require(parent in self.branches and self.branches[parent]['run_id'] == r, 'Educational parent missing')
                require(p['baseline_dataset_id'] in self.datasets, 'Educational baseline missing')
                require(self.datasets[p['baseline_dataset_id']]['branch_id'] == parent, 'Baseline belongs to different branch')
                require(any(d['payload']['proposal_id'] == p['proposal_id'] and d['run_id'] == r
                            for d in self.decisions.values()), 'Educational branch requires recorded selection')
            self.branches[b] = e
        elif t == 'artifact.registered':
            self.register(p['artifact'], root, verify)
        elif t == 'dataset.registered':
            require(b in self.branches, 'Dataset branch missing')
            require(p['dataset_id'] not in self.datasets, 'Duplicate dataset')
            require(set(p['parent_dataset_ids']) <= self.datasets.keys(), 'Unknown parent dataset')
            for parent in p['parent_dataset_ids']:
                require(self.datasets[parent]['payload']['sample_id'] == p['sample_id'], 'Cross-sample dataset')
                origin = self.datasets[parent]['branch_id']
                require(origin == b or self.branches[b]['payload']['parent_branch_id'] == origin, 'Cross-branch dataset')
            roles = [x['role'] for x in p['artifact_roles'] if x['role'] != 'other']
            require(len(set(roles)) == len(roles), 'Duplicate read roles')
            require(not ('SE' in roles and ('R1' in roles or 'R2' in roles)), 'Mixed SE/PE roles')
            require(set(x['artifact_id'] for x in p['artifact_roles']) <= self.artifacts.keys(), 'Unknown dataset artifact')
            if p['kind'] == 'reads':
                paired = [self.artifacts[x['artifact_id']] for x in p['artifact_roles'] if x['role'] in ('R1', 'R2')]
                require(len({a['producer_step_id'] for a in paired}) <= 1, 'Mixed raw/processed read mates')
                for a in paired:
                    if a['producer_step_id']:
                        require(self.steps[a['producer_step_id']]['branch_id'] == b, 'Read mate belongs to different branch')
            self.datasets[p['dataset_id']] = e
        elif t == 'step.started':
            require(s not in self.steps, 'Duplicate step start')
            require(set(p['input_artifact_ids']) <= self.artifacts.keys(), 'Unknown input artifact')
            if root and verify:
                for aid in p['input_artifact_ids']:
                    verify_artifact(root, self.artifacts[aid])
            require(set(p['input_dataset_ids']) <= self.datasets.keys(), 'Unknown input dataset')
            for dsid in p['input_dataset_ids']:
                ds = self.datasets[dsid]
                require(ds['payload']['sample_id'] == p['sample_id'], 'Step/sample mismatch')
                require(ds['branch_id'] == b or self.branches[b]['payload']['baseline_dataset_id'] == dsid,
                        'Step dataset is outside branch')
            for dep in p['depends_on_step_ids']:
                require(dep in self.finished and self.finished[dep]['payload']['status'] == 'succeeded', 'Dependency not successful')
                require(self.steps[dep]['run_id'] == r, 'Cross-run dependency')
                require(self.steps[dep]['payload']['sample_id'] in (None, p['sample_id']), 'Cross-sample dependency')
                require(self.steps[dep]['branch_id'] == b or self.branches[b]['payload']['parent_branch_id'] == self.steps[dep]['branch_id'], 'Cross-branch dependency')
            if p['retry_of']:
                require(p['retry_of'] in self.steps and p['retry_of'] != s, 'Unknown retry target')
                old = self.steps[p['retry_of']]
                require(old['payload']['step_key'] == p['step_key'] and old['payload']['sample_id'] == p['sample_id'], 'Incompatible retry')
            self.steps[s] = e
        elif t == 'step.finished':
            require(s in self.steps and s not in self.finished, 'Missing start / duplicate terminal event')
            require((r, b) == (self.steps[s]['run_id'], self.steps[s]['branch_id']), 'Step context mismatch')
            execution = p['execution']
            if p['status'] == 'succeeded' and execution:
                require(execution['exit_code'] == 0 and execution['started_at'] and execution['finished_at'], 'Successful execution lacks times/zero exit')
            if p['status'] in ('skipped', 'cancelled'):
                require(bool(p['reason']), 'Missing reason')
            for a in p['output_artifacts']:
                require(a['producer_step_id'] == s, 'Wrong producer step')
                self.register(a, root, verify)
            if execution:
                require(set(execution['log_artifact_ids']) <= self.artifacts.keys(), 'Unknown execution log')
            if p['result'] is not None:
                validate_result(p['result'], self.artifacts, allow_unknown or e['extensions'].get('ngsme.allow_unknown_result') is True)
                if p['result']['result_type'] == 'fastqc.analysis':
                    started = self.steps[s]['payload']
                    context = p['result']['context']
                    require(context['sample_id'] == started['sample_id'], 'Result sample differs from step')
                    require(context['dataset_id'] in started['input_dataset_ids'], 'Result dataset differs from step')
                    require(set(p['result']['provenance']['input_artifact_ids']) <= set(started['input_artifact_ids']), 'Result input differs from step')
                if root and verify:
                    for aid in self.steps[s]['payload']['input_artifact_ids']:
                        verify_artifact(root, self.artifacts[aid])
                    for a in p['output_artifacts']:
                        if a['kind'] == 'analysis.json' and a['location']['type'] == 'project_relative':
                            require(read_json(local_path(root, a['location']['path'])) == p['result'], 'Embedded result differs from copy')
            self.finished[s] = e
        elif t == 'decision.recorded':
            require(p['decision_id'] not in self.decisions, 'Duplicate decision')
            proposal_event = self.events.get(p['proposal_event_id'])
            require(proposal_event and proposal_event['event_type'] == 'step.finished', 'Unknown proposal event')
            result = proposal_event['payload']['result']
            require(result and proposal_event['run_id'] == r, 'Proposal run mismatch')
            proposals = [result['preprocessing_plan']] + result['educational_experiments']
            require(p['proposal_id'] in {x['proposal_id'] for x in proposals if x}, 'Unknown proposal')
            require(set(p['finding_ids']) <= {f['finding_id'] for f in result['findings']}, 'Unknown decision finding')
            require(bool(p['reason']) and (p['selected_by'] != 'policy' or p['policy_id']), 'Decision needs reason/policy')
            self.decisions[p['decision_id']] = e
        elif t == 'run.finished':
            require(set(p['selected_artifact_ids']) <= self.artifacts.keys(), 'Unknown final artifacts')
            unfinished = {sid for sid, start in self.steps.items() if start['run_id'] == r and sid not in self.finished}
            require(set(p['unfinished_step_ids']) == unfinished, 'Unfinished steps not accurately reported')
            require(p['status'] != 'succeeded' or not unfinished, 'Successful run with unfinished steps')
            self.closed_runs.add(r)
        self.events[e['event_id']] = e

    def register(self, a, root, verify):
        require(a['artifact_id'] not in self.artifacts, 'Duplicate artifact_id')
        if a['producer_step_id']:
            require(a['producer_step_id'] in self.steps, 'Unknown producer step')
        if a['location']['type'] == 'project_relative' and root:
            local_path(root, a['location']['path'])
        if verify:
            verify_artifact(root, a)
        self.artifacts[a['artifact_id']] = a


class History:
    def __init__(self, project):
        self.root = Path(project).resolve()
        self.root.mkdir(parents=True, exist_ok=True)
        self.path = self.root / 'project_history.jsonl'
        self.lock = self.root / 'project_history.lock'
        self._append_state = None
        require(not self.path.is_symlink(), 'Journal must not be symlink')

    def read(self, *, through=None, verify=False, prefix=False, allow_unknown=False):
        state, raw, damage = State(), bytearray(), None
        if self.path.exists():
            with self.path.open('rb') as f:
                while True:
                    if through is not None and len(state.events) >= through:
                        break
                    line = f.readline(MAX_RECORD_BYTES + 1)
                    if not line:
                        break
                    try:
                        require(len(line) <= MAX_RECORD_BYTES and line.endswith(b'\n'), 'Incomplete or oversized history record')
                        e = loads(line)
                        # Avoid contaminating confirmed prefix when a record fails halfway.
                        candidate = copy.deepcopy(state) if prefix else state
                        candidate.apply(e, self.root, verify, allow_unknown)
                        state = candidate
                        raw.extend(line)
                    except (HistoryError, OSError) as error:
                        damage = f'History damaged after seq {len(state.events)}: {error}'
                        if not prefix:
                            raise HistoryError(damage) from error
                        break
        require(through is None or through == len(state.events), 'Snapshot seq unavailable')
        return state, bytes(raw), damage

    def append(self, event):
        request = copy.deepcopy(event)
        redact_execution(request)
        require('seq' not in request and 'recorded_at' not in request, 'seq/recorded_at belong to writer')
        request.setdefault('schema_version', '1.0.0')
        request.setdefault('extensions', {})
        request.setdefault('actor', {'name': 'ngsme-history', 'version': '1.0.0'})
        request.setdefault('occurred_at', now())
        request.setdefault('event_id', uid())
        for k in ('run_id', 'branch_id', 'step_id'):
            request.setdefault(k, None)
        validate(dict(request, seq=1, recorded_at=now()), 'history-event')
        with locked(self.lock):
            stamp = self._stamp()
            if self._append_state and self._append_state[0] == stamp:
                state = self._append_state[1]
            else:
                state, _, _ = self.read()
            # State.apply can reject a record after checking some fields. Rebuild on any error.
            self._append_state = None
            previous = state.events.get(request['event_id'])
            if previous:
                if 'occurred_at' not in event:
                    request['occurred_at'] = previous['occurred_at']
                comparable = {k: v for k, v in previous.items() if k not in ('seq', 'recorded_at')}
                require(comparable == request, 'event_id conflicts with different content')
                return previous
            event = dict(request, seq=len(state.events) + 1, recorded_at=now())
            state.apply(event, self.root, verify=True)
            record = encoded(event)
            require(len(record) <= MAX_RECORD_BYTES, 'History record exceeds 64 MiB limit')
            with self.path.open('ab') as f:
                f.write(record)
                f.flush()
                import os
                os.fsync(f.fileno())
            self._append_state = (self._stamp(), state)
            return copy.deepcopy(event)

    def _stamp(self):
        try:
            s=self.path.stat()
            return (s.st_dev,s.st_ino,s.st_size,s.st_mtime_ns,s.st_ctime_ns)
        except FileNotFoundError:
            return None

    def emit(self, event_type, payload, *, project_id=None, run_id=None, branch_id=None, step_id=None, **options):
        if project_id is None:
            # append() validates the full journal under the writer lock.
            require(self.path.is_file(),'Project not initialized')
            with self.path.open('rb') as stream:
                first=stream.readline(MAX_RECORD_BYTES+1)
            require(first.endswith(b'\n') and len(first)<=MAX_RECORD_BYTES,'First history record is incomplete')
            project_id = loads(first).get('project_id')
        return self.append(dict(event_type=event_type, payload=payload, project_id=project_id,
                                run_id=run_id, branch_id=branch_id, step_id=step_id, **options))

    def init(self, name=None, goal='', settings=None):
        if self.path.exists() and self.path.stat().st_size:
            return next(iter(self.read()[0].events.values()))
        payload = {'name': name or self.root.name, 'goal': goal, 'settings': settings or {}}
        try:
            return self.emit('project.created', payload, project_id=uid())
        except HistoryError:
            state = self.read()[0]
            if state.project:
                first = next(iter(state.events.values()))
                require(first['payload'] == payload, 'Concurrent initialization settings conflict')
                return first
            raise

    def snapshot(self, through=None):
        with locked(self.lock):
            state, data, _ = self.read(through=through)
        return {'project_id': state.project, 'last_seq': len(state.events), 'prefix_sha256': hashlib.sha256(data).hexdigest()}

    def recover_tail(self):
        with locked(self.lock):
            data = self.path.read_bytes()
            require(data and not data.endswith(b'\n'), 'Recovery only supports incomplete final line')
            cut = data.rfind(b'\n') + 1
            lines = data[:cut].splitlines(keepends=True)
            state = State()
            for line in lines:
                state.apply(loads(line), self.root)
            recovery = self.root / 'recovery' / uid()
            recovery.mkdir(parents=True)
            atomic(recovery / 'original.jsonl', data)
            atomic(recovery / 'tail.bin', data[cut:])
            doc = {'recorded_at': now(), 'action': 'explicit_recover_incomplete_tail', 'confirmed_seq': len(lines),
                   'original_sha256': hashlib.sha256(data).hexdigest(), 'prefix_sha256': hashlib.sha256(data[:cut]).hexdigest()}
            atomic(recovery / 'recovery.json', encoded(doc, True))
            atomic(self.path, data[:cut])
            return doc
