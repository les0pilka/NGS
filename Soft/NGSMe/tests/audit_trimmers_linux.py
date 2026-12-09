"""Independent audit of real 0.4.5 smoke runs, invoked with their run directory.

Reads only test inputs/products; no changes to original FASTQ. Stdlib only.
"""
import gzip
import hashlib
import json
from pathlib import Path
import sys


def records(path):
    with gzip.open(path, 'rb') as stream:
        while header := stream.readline():
            seq, plus, qual = stream.readline(), stream.readline(), stream.readline()
            assert header.startswith(b'@') and plus.startswith(b'+')
            assert all(x.endswith(b'\n') for x in (header, seq, plus, qual))
            seq, qual = seq.rstrip(b'\r\n'), qual.rstrip(b'\r\n')
            assert seq and len(seq) == len(qual) and all(33 <= q <= 126 for q in qual)
            name = header.split()[0][1:]
            if name.endswith((b'/1', b'/2')): name = name[:-2]
            yield name, seq, qual


def main():
    root = Path(sys.argv[1]).resolve()
    project = root / 'projects' / 'PE и SE'
    sources = [next((project / 'FastQ').glob('*R1*.gz')), next((project / 'FastQ').glob('*R2*.gz'))]
    raw = [{n: (s, q) for n, s, q in records(p)} for p in sources]
    assert len(raw[0]) == len(raw[1]) == 100000 and list(raw[0]) == list(raw[1])
    source_hashes = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sources}
    plans = {}
    for path in (project / 'FastQC' / 'Analysis').glob('run-*/*-variants/*.execution.json'):
        value = json.loads(path.read_text())
        assert value['execution']['status'] == 'success', path
        plans[Path(value['execution']['reads_directory'])] = value
    rows = []
    for run in sorted((project / 'FastQ' / 'Trimmed').iterdir()):
        if run.name.startswith('.'): continue
        files = sorted(run.glob('*.fastq.gz'))
        assert files, run
        pe = any('_R2.fastq.gz' in p.name for p in files)
        row = {'run': run.name, 'mode': 'PE' if pe else 'SE', 'files': []}
        ids = {}
        for file in files:
            side = 1 if '_R2.fastq.gz' in file.name else 0
            singleton = '_singletons.' in file.name
            names, bases, minimum, maximum, n_quality_resets = [], 0, None, 0, 0
            for name, seq, qual in records(file):
                assert name in raw[side], (file, name)
                originals = [raw[0][name], raw[1][name]] if singleton else [raw[side][name]]
                # BBMap Read.fixQuality() sets the quality of N to zero. Permit
                # only that documented normalization, not arbitrary score edits.
                matches = []
                for s, q in originals:
                    pos = s.find(seq)
                    while pos >= 0:
                        original_q = q[pos:pos+len(seq)]
                        allowed = all(a == b or run.name.startswith('bbduk-') and base == ord('N') and b == 33
                                      for base, a, b in zip(seq, original_q, qual))
                        if allowed: matches.append(sum(a != b for a, b in zip(original_q, qual)))
                        pos = s.find(seq, pos + 1)
                assert matches, (file, name)
                n_quality_resets += min(matches)
                names.append(name); bases += len(seq)
                minimum = len(seq) if minimum is None else min(minimum, len(seq))
                maximum = max(maximum, len(seq))
            assert len(set(names)) == len(names), file
            ids['singleton' if singleton else str(side)] = names
            policy_min = plans[run]['parameters']['minimum_length'] if run in plans else 36
            assert minimum is None or minimum >= policy_min, (file, minimum, policy_min)
            row['files'].append({'name': file.name, 'reads': len(names), 'bases': bases,
                                 'minimum_length': minimum, 'maximum_length': maximum, 'N_quality_reset_to_zero': n_quality_resets})
        if pe:
            assert ids['0'] == ids['1'], run
            assert not set(ids['0']) & set(ids.get('singleton', [])), run
            assert len(ids['0']) + len(ids.get('singleton', [])) <= 100000
        if run in plans:
            row.update(tool=plans[run]['tool'], variant=plans[run]['id'], parameters=plans[run]['parameters'])
        rows.append(row)
    assert len(plans) == 16, len(plans)
    assert len(rows) >= 24, len(rows)
    from ngsme_history import History
    state = History(project).read(verify=True)[0]
    events = list(state.events.values())
    started = {e['step_id'] for e in events if e['event_type'] == 'step.started'}
    finished = {e['step_id'] for e in events if e['event_type'] == 'step.finished'}
    assert started == finished
    failures = [e for e in events if e['event_type'] == 'step.finished' and e['payload']['status'] == 'failed']
    assert not failures, failures
    result = {'source_pairs': 100000, 'source_sha256': source_hashes, 'runs': rows,
              'variants_verified': len(plans), 'history_events_verified': len(events),
              'checks': ['gzip CRC', 'FASTQ structure', 'read IDs', 'mate order', 'minimum length',
                         'sequence is an input substring; quality preserved except BBDuk N-to-Q0', 'singleton separation', 'immutable history']}
    (root / 'audit.json').write_text(json.dumps(result, ensure_ascii=False, indent=2) + '\n')
    print(json.dumps({'runs': len(rows), 'variants': len(plans), 'history_events': len(events), 'status': 'PASS'}))


if __name__ == '__main__': main()
