"""Small structured Bash bridge. Bash runs tools; this module only records events.

Files are archived before publication so a subsequent FastQC run cannot change
registered reports. Large read files use hard links where possible, with explicit
unhashed-read limitations. No commands from reports are executed here.
"""
import argparse
import copy
import os
import shutil
import sys
from pathlib import Path

from . import NGSME_VERSION
from .io import atomic, digest, encoded, local_path, read_json
from .validation import HistoryError, require
from .writer import History, artifact, now, uid

KEYS = {'prefetch': 'sra.download', 'fasterq-dump': 'sra.convert', 'fastqc': 'qc.fastqc',
        'fastp': 'reads.trim', 'trimmomatic': 'reads.trim', 'trim_galore': 'reads.trim',
        'cutadapt': 'reads.trim', 'bbduk.sh': 'reads.trim', 'sickle': 'reads.trim'}
TRIMMERS = {name for name, step in KEYS.items() if step == 'reads.trim'}


def context(path):
    c = read_json(path)
    return c, History(c['project'])


def save(path, c):
    atomic(path, encoded(c, True))


def emit(h, c, kind, payload, step=None, branch=None):
    recorded=h.emit(kind, payload, run_id=c['run_id'], branch_id=branch or c['branch_id'], step_id=step,
                    actor={'name': 'NGSMe', 'version': NGSME_VERSION})
    if kind in ('step.started','step.finished','decision.recorded') and os.environ.get('NGSME_MONITOR_DIR'):
        from .monitor_events import history
        history(c,kind,payload,step)
    return recorded


def archive_file(h, c, source, directory, producer=None, kind=None, identifier=None):
    source = Path(source).resolve()
    require(source.is_file(), 'Missing material: ' + str(source))
    directory.mkdir(parents=True, exist_ok=True)
    target = directory / (uid() + '-' + source.name)
    reads = source.name.lower().endswith(('.fastq', '.fq', '.fastq.gz', '.fq.gz', '.fas'))
    if reads:
        try:
            os.link(source, target)
        except OSError:
            shutil.copyfile(source, target)
    else:
        shutil.copyfile(source, target)
    a = artifact(h.root, target, kind=kind or ('reads' if reads else 'tool.report'), producer=producer,
                 artifact_id=identifier, hash_file=not reads, description='Immutable publication copy')
    return a


def register(h, c, a):
    emit(h, c, 'artifact.registered', {'artifact': a})
    return a['artifact_id']


def option(args, *names):
    for name in names:
        if name in args and args.index(name) + 1 < len(args):
            return args[args.index(name) + 1]
    return None


def outputs(tool, args):
    paths = []
    directory = option(args, '--outdir', '--output-directory', '--output_dir')
    if directory and Path(directory).is_dir():
        suffixes = (('.sra', '.vdbcache') if tool == 'prefetch' else ('.zip', '.html') if tool == 'fastqc'
                    else ('.fq.gz', '.fq', '.txt', '.json') if tool == 'trim_galore' else ('.fastq', '.fq', '.fas'))
        base = Path(directory) / args[0] if tool == 'prefetch' and args else Path(directory)
        paths = [p for p in base.rglob('*') if p.is_file() and p.name.lower().endswith(suffixes)]
    elif tool == 'fastp':
        paths = [Path(p) for name in ('-o', '-O', '--unpaired1', '--unpaired2', '--html', '--json') if (p := option(args, name)) and Path(p).is_file()]
    elif tool == 'trimmomatic':
        paths = [Path(p) for p in args if Path(p).is_file() and not p.startswith('-')]
    elif tool in ('cutadapt', 'sickle'):
        names = ('-o', '-p', '--json') if tool == 'cutadapt' else ('-o', '-p', '-s')
        paths = [Path(p) for name in names if (p := option(args, name)) and Path(p).is_file()]
    elif tool == 'bbduk.sh':
        paths = [Path(arg.split('=', 1)[1]) for arg in args if arg.split('=', 1)[0] in ('out', 'out2', 'stats') and '=' in arg]
        paths = [p for p in paths if p.is_file()]
    return sorted(set(paths), key=str)


def session(project, path, plan_path=None, operation=None, resume_id=None):
    plan=read_json(plan_path) if plan_path else None
    genome=bool(plan and plan.get('route_version')=='reads_to_variants.v2')
    if genome:
        from .genome_plan import validate_mapper_version
        validate_mapper_version(plan)
    h = History(project)
    if resume_id or (plan and plan.get('resume_from')):
        require(genome, 'Продолжение доступно только в полном цикле')
        from .resume import validate_start
        validate_start(h, plan, resume_id)
    h.init(settings={'history_introduced': '0.4.4', 'prior_operations': 'Not reconstructed; native files retained.'})
    c = {'project': str(h.root), 'run_id': uid(), 'branch_id': uid(), 'main_branch_id': None, 'sample_id': uid(),
         'dataset_id': None, 'analysis_event_id': None, 'analysis_step_id': None, 'current_step': None}
    c['main_branch_id'] = c['branch_id']
    if operation == 'variant-calling':
        # A confirmed calling session can succeed only after publishing a verified VCF.
        c.update(variant_calling=True, run_status='failed')
    if operation in ('quality','pdf-report'): c.update(run_status='failed',operation=operation)
    if plan:
        require(Path(plan['project']).resolve()==h.root,'План принадлежит другому проекту')
        if genome:
            c['sample_id']=plan['sample_id']
        else:
            from .cycle import validate_plan
            validate_plan(plan)
            c['sample_id']=plan['metadata'].get('sample_id') or c['sample_id']
    h.emit('run.started', {'mode': 'full_cycle' if plan else 'manual', 'profile': 'conservative' if genome else plan['profile'] if plan else 'unspecified',
                          'education_policy': 'off' if genome else plan['education']['policy'] if plan else 'suggest_only',
                          'settings': {'plan_id':plan['plan_id'],'plan_sha256':digest(plan_path),'route_version':plan['route_version'],
                                       **({'resume_from':resume_id, 'cycle_id':plan['cycle_id']} if resume_id else {})} if plan else
                          {'operation':operation,'sample_identity': 'not inferred from filename', 'hash_policy': 'reports/config/figures required; reads unverified'}}, run_id=c['run_id'])
    emit(h, c, 'branch.created', {'name': 'Основная', 'kind': 'main', 'parent_branch_id': None,
                                'baseline_dataset_id': None, 'proposal_id': None, 'hypothesis': None})
    if plan:
        if genome: from .genome_cycle import initialize
        else: from .cycle import initialize
        initialize(c,h,plan)
    save(path, c)
    return c


def tool_start(path, tool, version, argv):
    c, h = context(path)
    if os.environ.get('NGSME_MONITOR_DIR') and tool in ('prefetch','fasterq-dump'):
        from .monitor_events import event
        base=option(argv,'--output-directory') if tool=='prefetch' else option(argv,'--outdir')
        if base:
            target=Path(base)/argv[1] if tool=='prefetch' else Path(base).parent
            if h.root in target.resolve().parents: event('watch',path=str(target))
    step = uid()
    directory = h.root / 'runs' / c['run_id'] / c['branch_id'] / step
    directory.mkdir(parents=True)
    # Recognized commands supply paths as individual argv items; no evaluation.
    inputs = []
    for token in argv[1:]:
        if token.startswith('ILLUMINACLIP:'):
            token = token.split(':', 2)[1]
        elif tool == 'bbduk.sh':
            key, sep, value = token.partition('=')
            if not sep or key not in ('in', 'in1', 'in2', 'ref'):
                continue
            token = value
        elif tool == 'cutadapt' and token.startswith('file:'):
            token = token[5:]
        p = Path(token)
        if p.is_file() and p.resolve() not in inputs:
            inputs.append(p.resolve())
        elif tool == 'fasterq-dump' and p.is_dir():
            inputs.extend(f.resolve() for f in p.rglob('*') if f.is_file() and f.name.endswith(('.sra', '.sralite', '.vdbcache')))
    if c.get('cycle') and c.get('current_stats'):
        expected={Path(f['path']).resolve():f['sha256'] for f in read_json(c['current_stats'])['files'].values()}
        for p in inputs:
            if p in expected: require(digest(p)==expected[p], 'Frozen FASTQ changed since count: '+str(p))
        if c.get('analysis_output') and Path(c['analysis_output']).is_file():
            md=read_json(c['analysis_output'])['context']['metadata']
            if md.get('adapter_fasta') and md.get('adapter_sha256') and Path(md['adapter_fasta']).resolve() in inputs:
                require(digest(md['adapter_fasta'])==md['adapter_sha256'],'Confirmed adapter FASTA changed since analysis')
    aids = [register(h,c,artifact(h.root,p,kind='tool.input')) if c.get('cycle') else register(h, c, archive_file(h, c, p, directory / 'inputs')) for p in inputs]
    execution = {'argv': argv, 'cwd': {'type': 'project_relative', 'path': '.'}, 'tool_name': tool,
                 'tool_version': version.strip() or None, 'started_at': now(), 'finished_at': None, 'exit_code': None,
                 'log_artifact_ids': [], 'environment_artifact_id': None}
    deps = c.get('cycle_dependencies',[]) if c.get('cycle') else [c['analysis_step_id']] if c['branch_id'] != c['main_branch_id'] and c['analysis_step_id'] else []
    emit(h, c, 'step.started', {'step_key': KEYS[tool], 'sample_id': None if tool == 'fastqc' and not c.get('cycle') else c['sample_id'], 'input_artifact_ids': aids,
                              'input_dataset_ids': [c['dataset_id']] if c['dataset_id'] and (tool in TRIMMERS or c.get('cycle')) else [],
                              'depends_on_step_ids': deps, 'retry_of': None, 'planned_execution': execution}, step)
    c['current_step'] = {'step_id': step, 'directory': str(directory), 'tool': tool, 'execution': execution, 'inputs': [str(p) for p in inputs]}
    save(path, c)
    return (directory / 'execution.log').as_posix()


def tool_finish(path, rc):
    c, h = context(path)
    current = c['current_step']
    if c.get('cycle') and c.get('current_stats'):
        expected={Path(f['path']).resolve():f['sha256'] for f in read_json(c['current_stats'])['files'].values()}
        for name in current['inputs']:
            p=Path(name)
            if p in expected: require(digest(p)==expected[p], 'Frozen FASTQ changed during execution: '+str(p))
    require(current is not None, 'No started tool')
    step, directory, execution = current['step_id'], Path(current['directory']), current['execution']
    execution.update(finished_at=now(), exit_code=rc)
    arts = []
    log = directory / 'execution.log'
    if log.is_file():
        a = artifact(h.root, log, kind='execution.log', producer=step)
        arts.append(a)
        execution['log_artifact_ids'] = [a['artifact_id']]
    # Keep partial products on failure; a failed step never becomes success.
    product_roles = []
    actual_outputs = [p for p in outputs(current['tool'], execution['argv'][1:]) if str(p.resolve()) not in current['inputs']]
    for p in actual_outputs:
        if str(p.resolve()) not in current['inputs']:
            a = archive_file(h, c, p, directory / 'outputs', step)
            arts.append(a)
            if a['kind'] == 'reads':
                name = p.name
                role = ('other' if '_singletons.' in name else
                        'unpaired_R1' if 'unpaired1' in name else 'unpaired_R2' if 'unpaired2' in name else
                        'R1' if '_R1.' in name or '_1.' in name else 'R2' if '_R2.' in name or '_2.' in name else 'SE')
                product_roles.append({'artifact_id': a['artifact_id'], 'role': role})
    from datetime import datetime
    duration = (datetime.fromisoformat(execution['finished_at'].replace('Z', '+00:00')) - datetime.fromisoformat(execution['started_at'].replace('Z', '+00:00'))).total_seconds()
    tool = current['tool']
    products_present = bool(actual_outputs)
    if tool == 'fastqc':
        products_present = any(p.suffix == '.zip' and p.stat().st_size for p in actual_outputs) and any(p.suffix == '.html' and p.stat().st_size for p in actual_outputs)
    success = rc == 0 and products_present
    event = emit(h, c, 'step.finished', {'status': 'succeeded' if success else 'failed', 'reason': 'External process completed; raw-read/paired validation is performed by Bash before publishing the working dataset.',
        'execution': execution, 'duration_seconds': duration, 'output_artifacts': arts, 'result': None,
        'error': None if success else {'code': 'TOOL_EXIT' if rc else 'MISSING_PRODUCTS', 'message': str(rc), 'details': {}}, 'extensions': {}}, step)
    if success and product_roles and len({r['role'] for r in product_roles}) == len(product_roles):
        if any(r['role'] in ('R1', 'R2') for r in product_roles):
            # fasterq-dump's singleton file does not establish which mate it came from.
            for role in product_roles:
                if role['role'] == 'SE':
                    role['role'] = 'other'
        emit(h, c, 'dataset.registered', {'dataset_id': uid(), 'sample_id': c['sample_id'], 'kind': 'reads',
             'parent_dataset_ids': [c['dataset_id']] if c['dataset_id'] and tool in TRIMMERS else [],
             'artifact_roles': product_roles, 'context': {'producer_step_id': step, 'validation': 'not asserted here; separate Bash product/pair checks',
                 'selection': 'not promoted to main'}})
    c['current_step'] = None
    c['last_tool_step'] = step if success else None
    if c.get('cycle') and success: c['cycle_dependencies']=[step]
    save(path, c)
    return event


def publish_start(path, accession, stage, expected):
    """Record Bash's content/count checks and publication, including recovered files."""
    c, h = context(path)
    step = uid()
    directory = h.root / 'runs' / c['run_id'] / c['branch_id'] / step
    files = sorted(p for p in (Path(stage) / 'fastq').glob('*') if p.is_file() and not p.is_symlink())
    aids = [register(h, c, archive_file(h, c, p, directory / 'inputs')) for p in files]
    dependency = c.get('last_tool_step')
    state = h.read()[0]
    if dependency and state.steps[dependency]['payload']['step_key'] != 'sra.convert':
        dependency = None
    emit(h, c, 'step.started', {'step_key': 'reads.publish', 'sample_id': c['sample_id'],
         'input_artifact_ids': aids, 'input_dataset_ids': [], 'depends_on_step_ids': [dependency] if dependency else [],
         'retry_of': None, 'planned_execution': None}, step)
    c['publication'] = {'step_id': step, 'accession': accession, 'expected_reads': expected, 'directory': str(directory),
                        'started_at': now(), 'recovered_existing_conversion': dependency is None}
    save(path, c)
    return c['publication']


def publish_finish(path, rc):
    c, h = context(path)
    current = c['publication']
    step, accession = current['step_id'], current['accession']
    import re
    files = sorted(p for p in (h.root / 'FastQ').glob(accession + '*')
                   if p.is_file() and re.fullmatch(re.escape(accession) + r'(?:_[0-9]+)?\.fastq', p.name))
    arts = [archive_file(h, c, p, Path(current['directory']) / 'outputs', step) for p in files]
    success = rc == 0 and bool(arts)
    event = emit(h, c, 'step.finished', {'status': 'succeeded' if success else 'failed',
        'reason': 'Bash checked FASTQ records, expected read count and mate counts, then published files.' if success else 'FASTQ validation or publication failed; partial files remain unselected.',
        'execution': None, 'duration_seconds': None, 'output_artifacts': arts, 'result': None,
        'error': None if success else {'code': 'FASTQ_PUBLICATION', 'message': str(rc), 'details': {}},
        'extensions': {'ngsme.validation': {'expected_reads': current['expected_reads'],
                       'started_at': current['started_at'], 'finished_at': now(),
                       'recovered_existing_conversion': current['recovered_existing_conversion'],
                       'validator': 'NGSMe 0.4.4 publish_conversion_fastq_impl/validate_conversion_fastq'}}}, step)
    c['publication'] = None
    save(path, c)
    return event


def analysis_start(path, output, mode, reports, sample=None, metadata=None):
    c, h = context(path)
    step, dataset = uid(), uid()
    if not c.get('cycle'): c['branch_id'] = c['main_branch_id']
    supplied = read_json(metadata) if metadata else {}
    dataset = c['dataset_id'] if c.get('cycle') else supplied.get('dataset_id') or dataset
    state = h.read()[0]
    existing = state.datasets.get(dataset)
    c['sample_id'] = c['sample_id'] if c.get('cycle') else sample or supplied.get('sample_id') or (existing['payload']['sample_id'] if existing else uid())
    c['dataset_id'] = dataset
    directory = h.root / 'runs' / c['run_id'] / c['branch_id'] / step
    aids, dependencies = {}, set()
    roles = ['SE'] if mode == 'se' else ['R1', 'R2']
    for side, p in zip(roles, reports):
        sha = digest(p)
        matches = [a for a in state.artifacts.values() if a['sha256'] == sha and a['producer_step_id'] in state.finished
                   and state.steps[a['producer_step_id']]['run_id'] == c['run_id']
                   and state.steps[a['producer_step_id']]['branch_id'] == c['branch_id']
                   and state.steps[a['producer_step_id']]['payload']['step_key'] == 'qc.fastqc'
                   and state.finished[a['producer_step_id']]['payload']['status'] == 'succeeded']
        if len(matches) == 1:
            aids[side] = matches[0]['artifact_id']
            dependencies.add(matches[0]['producer_step_id'])
        else:
            a = archive_file(h, c, p, directory / 'inputs', kind='fastqc.input')
            aids[side] = register(h, c, a)
    if existing:
        require(existing['payload']['sample_id'] == c['sample_id'] and (existing['branch_id'] == c['branch_id'] or c.get('cycle') and state.branches[c['branch_id']]['payload']['baseline_dataset_id']==dataset), 'Explicit dataset belongs to different sample/branch')
    else:
        emit(h, c, 'dataset.registered', {'dataset_id': dataset, 'sample_id': c['sample_id'], 'kind': 'qc_reports',
             'parent_dataset_ids': [], 'artifact_roles': [{'artifact_id': aid, 'role': role} for role, aid in aids.items()],
             'context': {'mode': mode, 'pairing_basis': 'explicit_user_selection', 'raw_reads_available': False}})
    emit(h, c, 'step.started', {'step_key': 'qc.interpret', 'sample_id': c['sample_id'], 'input_artifact_ids': list(aids.values()),
         'input_dataset_ids': [dataset], 'depends_on_step_ids': sorted(dependencies), 'retry_of': None, 'planned_execution': None}, step)
    c['analysis_step_id'], c['analysis_started_at'] = step, now()
    c['analysis_output'], c['analysis_input_ids'] = str(output), aids
    save(path, c)
    atomic(Path(output).with_suffix('.artifact-ids.json'), encoded(aids))
    return c


def analysis_finish(path, rc, text, argv):
    c, h = context(path)
    step = c['analysis_step_id']
    output = Path(c['analysis_output'])
    result = read_json(output) if rc == 0 else None
    arts = []
    if result:
        state = h.read()[0]
        for a in result['extensions']['ngsme.artifacts']:
            if a['artifact_id'] in state.artifacts:
                require(a['sha256'] == state.artifacts[a['artifact_id']]['sha256'], 'Input changed during analysis')
                continue
            # Generated figures/config are already in the unique analysis directory.
            require(a['location']['type'] == 'project_relative', 'Integration requires local portable artifacts')
            new = copy.deepcopy(a)
            new['producer_step_id'] = step
            arts.append(new)
        arts.append(artifact(h.root, output, kind='analysis.json', producer=step))
    log_ids = []
    for extra,kind in ((output.with_suffix('.summary.txt'),'analysis.summary.txt'),
                       (output.parent/'logs/stdout.log','execution.log'),(output.parent/'logs/stderr.log','execution.log')):
        if extra.is_file():
            a=artifact(h.root,extra,kind=kind,producer=step)
            arts.append(a)
            if kind=='execution.log': log_ids.append(a['artifact_id'])
    log_directory = h.root / 'runs' / c['run_id'] / c['branch_id'] / step / 'outputs'
    if Path(text).is_file():
        if rc == 0:
            arts.append(artifact(h.root, text, kind='analysis.txt', producer=step))
        else:
            a = archive_file(h, c, text, log_directory, step, kind='execution.log')
            arts.append(a)
            log_ids.append(a['artifact_id'])
    stderr = Path(str(text) + '.stderr')
    if stderr.is_file() and stderr.stat().st_size:
        a = archive_file(h, c, stderr, log_directory, step, kind='execution.log')
        arts.append(a)
        log_ids.append(a['artifact_id'])
    from fastqc_analyzer import __version__, __build__
    execution = {'argv': argv, 'cwd': {'type': 'project_relative', 'path': '.'}, 'tool_name': 'fastqc-analyzer', 'tool_version': f'{__version__} ({__build__})',
        'started_at': c['analysis_started_at'], 'finished_at': now(), 'exit_code': rc, 'log_artifact_ids': log_ids, 'environment_artifact_id': None}
    event = emit(h, c, 'step.finished', {'status': 'succeeded' if rc == 0 else 'failed', 'reason': 'Analysis computation; scientific decision is in result.',
         'execution': execution, 'duration_seconds': None, 'output_artifacts': arts, 'result': result,
         'error': None if rc == 0 else {'code': 'ANALYZER_EXIT', 'message': str(rc), 'details': {}}, 'extensions': {}}, step)
    c['analysis_event_id'] = event['event_id']
    save(path, c)
    if c.get('cycle') and result:
        c['cycle_dependencies']=[step]; save(path,c)
    if result and not c.get('cycle') and result['preprocessing_plan']['decision'] == 'NOT_INDICATED':
        emit(h, c, 'decision.recorded', {'decision_id': uid(), 'proposal_id': result['preprocessing_plan']['proposal_id'], 'proposal_event_id': event['event_id'],
             'selected_by': 'policy', 'policy_id': 'preserve_main_when_not_indicated.v1', 'reason': 'Keep main dataset unchanged; education is separate.', 'finding_ids': []})
        skip = uid()
        emit(h, c, 'step.started', {'step_key': 'reads.trim', 'sample_id': c['sample_id'], 'input_artifact_ids': [],
             'input_dataset_ids': [c['dataset_id']], 'depends_on_step_ids': [step], 'retry_of': None, 'planned_execution': None}, skip)
        emit(h, c, 'step.finished', {'status': 'skipped', 'reason': 'NOT_INDICATED: main reads unchanged.', 'execution': None,
             'duration_seconds': None, 'output_artifacts': [], 'result': None, 'error': None, 'extensions': {}}, skip)
    return event


def select_education(path, proposal, reads):
    c, h = context(path)
    state = h.read()[0]
    result = state.events[c['analysis_event_id']]['payload']['result']
    exp = next((e for e in result['educational_experiments'] if e['proposal_id'] == proposal), None)
    require(exp is not None, 'Unknown educational proposal')
    c['branch_id'] = c['main_branch_id']
    # Explicitly selected read files form a raw baseline; reports alone are not reads.
    dataset = uid()
    directory = h.root / 'runs' / c['run_id'] / 'baselines' / dataset
    roles = ['SE'] if len(reads) == 1 else ['R1', 'R2']
    ids = [register(h, c, archive_file(h, c, p, directory)) for p in reads]
    emit(h, c, 'dataset.registered', {'dataset_id': dataset, 'sample_id': c['sample_id'], 'kind': 'reads', 'parent_dataset_ids': [],
         'artifact_roles': [{'artifact_id': aid, 'role': role} for aid, role in zip(ids, roles)],
         'context': {'pairing_basis': 'explicit_selected_inputs; validated by Bash before trim', 'relation_to_reports': 'filename matching; not proven by sequence identity'}})
    emit(h, c, 'decision.recorded', {'decision_id': uid(), 'proposal_id': proposal, 'proposal_event_id': c['analysis_event_id'],
         'selected_by': 'user', 'policy_id': None, 'reason': 'User explicitly requested variant count and trimmer in NGSMe.', 'finding_ids': []})
    branch = uid()
    emit(h, c, 'branch.created', {'name': proposal, 'kind': 'educational', 'parent_branch_id': c['main_branch_id'],
         'baseline_dataset_id': dataset, 'proposal_id': proposal, 'hypothesis': exp['hypothesis']}, branch=branch)
    c['branch_id'], c['dataset_id'] = branch, dataset
    save(path, c)
    return c


def close(path):
    c, h = context(path)
    state = h.read()[0]
    unfinished = [s for s, e in state.steps.items() if e['run_id'] == c['run_id'] and s not in state.finished]
    failed = [e for e in state.finished.values() if e['run_id'] == c['run_id'] and e['payload']['status'] == 'failed']
    status=('partial' if unfinished or failed else c.get('run_status','succeeded'))
    if c.get('variant_calling') and not unfinished and failed: status='failed'
    if c.get('operation') in ('quality','pdf-report') and failed: status='failed'
    if c.get('genome') and (unfinished or failed or c.get('run_status')!='succeeded' or
                            not c.get('genome_call') or not c.get('genome_results')): status='failed'
    if c.get('run_status')=='cancelled': status='cancelled'
    c['run_status']=status
    save(path,c)
    if c.get('cycle'):
        summary={'schema_version':'1.0.0','run_id':c['run_id'],'status':status,
                 'final_dataset_id':c.get('final_dataset_id'),'selected_artifact_ids':c.get('selected_artifact_ids',[]),
                 'unfinished_step_ids':unfinished,'education_promoted':False}
        if c.get('genome'):
            if c.get('resume_from'):
                summary.update(resume_from=c['resume_from'], cycle_id=c['cycle_id'])
            summary.update(route_version='reads_to_variants.v2',bam=c.get('genome_bam'),mapping_bam=c.get('initial_mapping_bam'),calling_directory=c.get('genome_call'))
            if c.get('genome_results'):
                results=Path(c['genome_results'])
                summary.update(results_directory=str(results),vcfs=[str(results/n) for n in read_json(results/'manifest.json')['vcf']])
        if c.get('monitoring_path'): summary['monitoring']=c['monitoring_path']
        summary_path=Path(c.get('genome_root') or c['run_directory'])/'run_summary.json'
        atomic(summary_path,encoded(summary,True))
        register(h,c,artifact(h.root,summary_path,kind='run.summary'))
    summary = ('Полный цикл: '+status+'; итоговый набор '+str(c.get('final_dataset_id')) if c.get('cycle')
               else 'Variant Calling — '+status if c.get('variant_calling')
               else 'Manual operation session; no automatic promotion of educational products.')
    if c.get('genome'): summary='Полный цикл FASTQ → BAM → VCF: '+status
    return h.emit('run.finished', {'status':status, 'selected_artifact_ids':c.get('selected_artifact_ids',[]),
        'unfinished_step_ids': unfinished, 'summary': summary,
        'extensions': {'ngsme.final_dataset_id':c.get('final_dataset_id')} if c.get('cycle') else {}}, run_id=c['run_id'])


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument('command', choices=('session', 'get', 'tool-start', 'tool-finish', 'publish-start', 'publish-finish', 'analysis-start', 'analysis-finish', 'education-select', 'close'))
    p.add_argument('--context', type=Path, required=True)
    p.add_argument('--project', type=Path)
    p.add_argument('--tool')
    p.add_argument('--version-string', default='')
    p.add_argument('--exit-code', type=int)
    p.add_argument('--output', type=Path)
    p.add_argument('--text', type=Path)
    p.add_argument('--mode', choices=('se', 'pe'))
    p.add_argument('--sample-id')
    p.add_argument('--metadata', type=Path)
    p.add_argument('--plan', type=Path)
    p.add_argument('--resume-id')
    p.add_argument('--operation', choices=('variant-calling','quality','pdf-report'))
    p.add_argument('--proposal-id')
    p.add_argument('--field', choices=('sample_id', 'dataset_id', 'branch_id', 'main_branch_id', 'run_id', 'analysis_step_id', 'analysis_event_id', 'last_tool_step'))
    argv = list(sys.argv[1:] if argv is None else argv)
    split = argv.index('--') if '--' in argv else len(argv)
    a = p.parse_args(argv[:split])
    args = argv[split+1:]
    try:
        if a.command == 'session': result = session(a.project, a.context, a.plan, a.operation, a.resume_id)
        elif a.command == 'get':
            print(context(a.context)[0][a.field])
            return 0
        elif a.command == 'tool-start':
            result = tool_start(a.context, a.tool, a.version_string, args)
            print(result)
            return 0
        elif a.command == 'tool-finish': result = tool_finish(a.context, a.exit_code)
        elif a.command == 'publish-start': result = publish_start(a.context, *args)
        elif a.command == 'publish-finish': result = publish_finish(a.context, a.exit_code)
        elif a.command == 'analysis-start': result = analysis_start(a.context, a.output, a.mode, args, a.sample_id, a.metadata)
        elif a.command == 'analysis-finish': result = analysis_finish(a.context, a.exit_code, a.text, args)
        elif a.command == 'education-select': result = select_education(a.context, a.proposal_id, args)
        else: result = close(a.context)
        print(encoded(result).decode(), end='')
        return 0
    except (OSError, HistoryError, KeyError, TypeError, ValueError) as e:
        print('[ОШИБКА ЖУРНАЛИРОВАНИЯ] ' + str(e), file=sys.stderr)
        return 3


if __name__ == '__main__':
    for stream in (sys.stdout, sys.stderr):
        if hasattr(stream, 'reconfigure'):
            stream.reconfigure(encoding='utf-8', newline='\n')
    raise SystemExit(main())
