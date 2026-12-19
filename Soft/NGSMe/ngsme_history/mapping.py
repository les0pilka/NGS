"""Validated mapping plans and provenance; external commands are run by Bash.

No arbitrary command strings, shell evaluation, reference downloads or automatic
reference selection. Each attempt owns its inputs, indexes and output directory.
"""
import argparse
import gzip
import os
import re
import sqlite3
import sys
from datetime import datetime
from pathlib import Path

from fastqc_analyzer.errors import AnalyzerError
from fastqc_analyzer.statistics import count_dataset
from . import NGSME_VERSION, mapme_adapter
from . import resource_manager as rm
from .bridge import context, emit, register, save
from .io import atomic, digest, encoded, read_json
from .validation import HistoryError, require
from .writer import artifact, now, uid

TOOLS = {'graphmap', 'gem3-mapper', 'dragmap', 'hisat-3n', 'nextgenmap',
         'minimap2', 'seqmap', 'bwa', 'hisat2', 'mapme'}
HISAT_BASE_CHANGES = ('C,T', 'T,C', 'A,G', 'G,A')
PRESETS = {'sr', 'map-ont', 'map-hifi', 'map-pb', 'lr:hq', 'splice', 'splice:hq', 'splice:sr'}
OPTIONS = {
    'graphmap': {'preset'}, 'gem3-mapper': set(), 'dragmap': set(), 'mapme': set(),
    'hisat-3n': {'base_change', 'strandness'}, 'hisat2': {'strandness'},
    'nextgenmap': {'min_identity'}, 'minimap2': {'preset'},
    'seqmap': {'mismatches', 'indels', 'available_memory_mb'}, 'bwa': {'max_diff', 'seed_length'},
}


def integer(value, low, high, name):
    require(type(value) is int and low <= value <= high, f'{name}: нужно целое число {low}–{high}')
    return value


def text(value, name):
    require(isinstance(value, str) and value.strip() and len(value) <= 1024
            and all(ord(c) >= 32 and ord(c) != 127 for c in value), f'Некорректное поле {name}')
    return value


def config(path, value=None):
    path = Path(path).resolve()
    c = read_json(path) if value is None else value
    require(isinstance(c, dict), 'Конфигурация должна быть объектом JSON')
    allowed = {'tool', 'mode', 'r1', 'r2', 'reference', 'organism', 'assembly', 'sample_id',
               'library', 'platform', 'threads', 'processes', 'sort_memory_mb', 'options'}
    require(not (c.keys() - allowed), 'Неизвестные поля конфигурации: ' + ', '.join(c.keys() - allowed))
    c = dict(c)
    require(c.get('tool') in TOOLS, 'Неизвестный картировщик')
    if c['tool'] == 'seqmap':
        require(type(c.get('processes',1)) is int and c.get('processes',1)==1,'Разделение FASTQ удалено. Для нескольких файлов используйте jobs и parallel_jobs')
        c['processes']=1
    else: require('processes' not in c, 'processes поддерживается только для SeqMap')
    require(c.get('mode') in ('se', 'pe'), 'Укажите mode: se или pe')
    require(c['tool'] != 'mapme' or c['mode'] == 'pe', 'MapMe поддерживает только парные короткие DNA-прочтения (PE)')
    for field in ('organism', 'assembly', 'sample_id'):
        c[field] = text(c.get(field), field)
    c.setdefault('library', 'dna'); c.setdefault('platform', 'illumina')
    require(c['library'] in ('dna', 'rna'), 'library: dna или rna')
    require(c['platform'] in ('illumina', 'ont', 'pacbio-hifi', 'pacbio-clr'), 'Неизвестная платформа')
    if c['mode'] == 'pe':
        require(c['tool'] not in ('graphmap', 'seqmap'), 'GraphMap и SeqMap: в NGSMe поддерживается только SE')
        require(c['platform'] == 'illumina', 'PE поддерживается для коротких Illumina чтений')
    else:
        require(not c.get('r2'), 'R2 несовместим с режимом SE')
    if c['library'] == 'rna':
        require(c['tool'] in ('hisat2', 'hisat-3n', 'minimap2'), 'Для RNA в этом интерфейсе используйте HISAT2, HISAT-3N или minimap2')
    if c['platform'] != 'illumina':
        require(c['tool'] in ('graphmap', 'minimap2'), 'Для длинных чтений здесь поддерживаются GraphMap и minimap2')
    c['threads'] = integer(c.get('threads', 1 if c['tool']=='seqmap' else 2), 1, 64, 'threads')
    c['sort_memory_mb'] = integer(c.get('sort_memory_mb', 256), 64, 65536, 'sort_memory_mb')
    for field in ('reference', 'r1') + (('r2',) if c['mode'] == 'pe' else ()):
        value = text(c.get(field), field)
        p = (path.parent / Path(value).expanduser()).resolve()
        require(p.is_file(), 'Файл отсутствует: ' + str(p))
        c[field] = str(p)
    require(c['mode'] != 'pe' or c['r1'] != c['r2'], 'R1 и R2 должны быть разными файлами')
    require(c['reference'] not in (c['r1'], c.get('r2')), 'Референс не может быть файлом прочтений')
    o = c.setdefault('options', {})
    require(isinstance(o, dict) and not o.keys() - OPTIONS[c['tool']], 'Неизвестные параметры выбранной программы')
    if c['tool'] == 'minimap2':
        default = {'illumina': 'sr', 'ont': 'map-ont', 'pacbio-hifi': 'map-hifi', 'pacbio-clr': 'map-pb'}[c['platform']]
        if c['library'] == 'rna': default = 'splice:sr' if c['platform'] == 'illumina' else 'splice'
        o.setdefault('preset', default)
        require(o['preset'] in PRESETS, 'Неизвестный preset minimap2')
        require(o['preset'].startswith('splice') == (c['library'] == 'rna'), 'Preset minimap2 не соответствует DNA/RNA')
        require(c['mode'] != 'pe' or o['preset'] in ('sr', 'splice:sr'), 'PE требует sr или splice:sr')
    if c['tool'] == 'graphmap':
        o.setdefault('preset', 'illumina' if c['platform'] == 'illumina' else 'default')
        require(o['preset'] in ('illumina', 'default', 'sensitive'), 'Неизвестный preset GraphMap')
    if c['tool'] == 'hisat-3n':
        require(o.get('base_change') in HISAT_BASE_CHANGES, 'HISAT-3N: укажите подтверждённую base_change: C,T / T,C / A,G / G,A')
    if c['tool'] in ('hisat2', 'hisat-3n'):
        o.setdefault('strandness', 'unstranded')
        require(o['strandness'] in (('unstranded', 'FR', 'RF') if c['mode'] == 'pe' else ('unstranded', 'F', 'R')), 'strandness не соответствует SE/PE')
        require(c['library'] == 'rna' or o['strandness'] == 'unstranded', 'RNA strandness неприменима к DNA')
    if c['tool'] == 'seqmap':
        o['mismatches'] = integer(o.get('mismatches', 2), 0, 5, 'mismatches')
        o['indels'] = integer(o.get('indels', 0), 0, 3, 'indels')
        require(o['indels'] <= o['mismatches'], 'indels не может превышать mismatches')
        if 'available_memory_mb' in o:
            o['available_memory_mb'] = integer(o['available_memory_mb'],64,1048576,'available_memory_mb')
    if c['tool'] == 'bwa':
        o.setdefault('max_diff', 0.04)
        value = o['max_diff']
        require(type(value) in (int, float) and ((type(value) is int and 0 <= value <= 10)
                or (type(value) is float and 0 < value < 1)), 'max_diff: целое 0–10 или доля (0,1)')
        o['seed_length'] = integer(o.get('seed_length', 32), 1, 100000, 'seed_length')
    if c['tool'] == 'nextgenmap':
        o.setdefault('min_identity', 0.65)
        require(type(o['min_identity']) in (float, int) and 0 < o['min_identity'] <= 1, 'min_identity: (0,1]')
    return c


def canonical_reference(source, destination):
    """Stream FASTA, preserving sequence and unique SAM-compatible sequence IDs."""
    opener = gzip.open if str(source).lower().endswith('.gz') else open
    sizes, current, total = {}, None, 0
    with opener(source, 'rt', encoding='ascii') as inp, Path(destination).open('w', encoding='ascii', newline='\n') as out:
        for line in inp:
            line = line.strip()
            if not line: continue
            if line.startswith('>'):
                require(current is None or sizes[current] > 0, 'Пустая последовательность FASTA')
                current = line[1:].split()[0] if line[1:].split() else ''
                require(re.fullmatch(r'[!-~]+', current) is not None and current[0] not in '*=' and current not in sizes,
                        'Пустой, повторный или недопустимый ID FASTA: ' + current)
                sizes[current] = 0; out.write('>' + current + '\n')
            else:
                bases = set(line.upper())
                require(current is not None and not bases - set('ACGTNRYKMSWBDHV'), 'Некорректная последовательность FASTA')
                sizes[current] += len(line); total += len(line)
                require(sizes[current] < 2147483647, 'Континг слишком длинный для BAM')
                out.write(line + '\n')
    require(sizes and sizes[current] > 0, 'Референс FASTA пуст')
    return {'sequences': sizes, 'total_bases': total}


def canonical_reads(source, target, paired=False, fasta=None, names=None, preserve=False, provenance=None, *, check=None):
    opener = gzip.open if str(source).lower().endswith('.gz') else open
    fasta_out = Path(fasta).open('w', encoding='ascii') if fasta else None
    names_out = Path(names).open('wb') if names else None
    identifiers = Path(provenance).open('wb') if provenance else None
    try:
        with opener(source, 'rb') as inp, Path(target).open('wb') as out:
            i = 0
            while header := inp.readline():
                if check is not None and i % 4096 == 0:
                    check()
                i += 1
                seq, plus, qual = inp.readline(), inp.readline(), inp.readline()
                require(header.startswith(b'@') and plus.startswith(b'+') and all(x.endswith(b'\n') for x in (header,seq,plus,qual)), 'Повреждённый FASTQ')
                name = header.split()[0][1:]
                if paired and name.endswith((b'/1', b'/2')): name = name[:-2]
                if identifiers:
                    identifiers.write(encoded({'original_header':header[1:].rstrip(b'\r\n').decode('ascii'),
                                               'original_id':header.split()[0][1:].decode('ascii'),
                                               'mapper_id':name.decode('ascii')}))
                if preserve:
                    require(name, 'Пустой ID прочтения')
                    out.write(header+seq+plus+qual)
                else:
                    require(0 < len(name) <= 254 and all(33 <= x <= 126 and x != 64 for x in name), 'ID прочтения несовместим с SAM')
                    out.write(b'@' + name + b'\n' + seq.rstrip(b'\r\n') + b'\n+\n' + qual.rstrip(b'\r\n') + b'\n')
                if fasta_out:
                    probe = f'probe{i}'
                    fasta_out.write('>' + probe + '\n' + seq.decode('ascii').strip() + '\n')
                    names_out.write(probe.encode() + b'\t' + name + b'\n')
    finally:
        if fasta_out: fasta_out.close()
        if names_out: names_out.close()
        if identifiers: identifiers.close()


# HTSlib applies the flag filter while reading the sort input, before any sort runs spill to disk.
MAPPED_SORT_INPUT = ('--input-fmt-option', 'filter=!(flag & 4)')


def commands(c, directory, tools):
    """Fixed argv adapters; no caller-supplied executable or arbitrary flags."""
    d = Path(directory); t = c['threads']; o = c['options']; tool = c['tool']
    ref = str(d / 'inputs/reference.fa'); index = str(d / 'index/reference')
    r1 = str(d / 'inputs/R1.fastq'); r2 = str(d / 'inputs/R2.fastq')
    sam = str(d / 'alignments.sam'); bam = str(d / 'alignments.sorted.bam')
    plan = []

    def add(label, key, executable, args, stdout=None, expected=()):
        prefix = tools[key]['prefix']
        # Legacy HISAT/NGM wrappers split absolute paths at spaces internally.
        # Commands run inside this attempt: controlled relative names avoid that
        # upstream defect without renaming the user's project or source files.
        arguments = [str(x) for x in args]
        arguments = [str(Path(x).relative_to(d)) if x.startswith(str(d)+os.sep) else x for x in arguments]
        plan.append({'label': label, 'prefix': prefix, 'argv': [str(Path(prefix) / 'bin' / executable)] + arguments,
                     'stdout': str(stdout or d / 'logs' / f'{len(plan)+1:02d}-{label}.stdout.log'),
                     'stderr': str(d / 'logs' / f'{len(plan)+1:02d}-{label}.stderr.log'),
                     'expected': list(map(str, expected))})

    exe = tools[tool]['command']
    pe = c['mode'] == 'pe'
    if tool == 'graphmap':
        opts = [] if o['preset'] == 'default' else ['-x', o['preset']]
        add('map', tool, exe, ['align', '-r', ref, '-d', r1, '-o', sam, '-t', t, '-B', 50] + opts, expected=[sam])
    elif tool == 'gem3-mapper':
        add('index', tool, 'gem-indexer', ['-i', ref, '-o', index, '-t', t], expected=[index + '.gem'])
        add('map', tool, exe, ['-I', index+'.gem', '-t', t, '-o', sam] + (['-1', r1, '-2', r2] if pe else ['-i', r1]), expected=[sam])
    elif tool == 'dragmap':
        idx = str(d / 'index')
        add('index', tool, exe, ['--build-hash-table', 'true', '--ht-reference', ref, '--output-directory', idx, '--ht-num-threads', t], expected=[d/'index/hash_table.cfg.bin'])
        add('map', tool, exe, ['-r', idx, '-1', r1, '--num-threads', t] + (['-2', r2] if pe else []), stdout=sam, expected=[sam])
    elif tool in ('hisat2', 'hisat-3n'):
        base = ['--base-change', o['base_change']] if tool == 'hisat-3n' else []
        add('index', tool, exe+'-build', ['-p', t] + base + [ref, index])
        opts = ['--no-spliced-alignment'] if c['library'] == 'dna' else []
        if o['strandness'] != 'unstranded': opts += ['--rna-strandness', o['strandness']]
        add('map', tool, exe, ['-x', index, '-p', t, '-S', sam, '--summary-file', str(d/'mapper-summary.txt')] + base + opts
            + (['-1', r1, '-2', r2] if pe else ['-U', r1]), expected=[sam, d/'mapper-summary.txt'])
    elif tool == 'nextgenmap':
        add('map', tool, exe, ['-r', ref, '-o', sam, '-t', t, '-i', o['min_identity']]
            + (['-1', r1, '-2', r2] if pe else ['-q', r1]), expected=[sam])
    elif tool == 'minimap2':
        add('index', tool, exe, ['-x', o['preset'], '-t', t, '-d', index+'.mmi', ref], expected=[index+'.mmi'])
        add('map', tool, exe, ['-ax', o['preset'], '-t', t, index+'.mmi', r1] + ([r2] if pe else []), stdout=sam, expected=[sam])
    elif tool == 'mapme':
        memory = ['--memory-limit', str(c['mapme_memory_mb']) + 'MiB'] if 'mapme_memory_mb' in c else []
        add('index', tool, exe, ['index', '--reference', ref, '--output', mapme_adapter.INDEX, *memory],
            expected=[d/mapme_adapter.INDEX/'metadata.json'])
        add('map', tool, exe, ['map', '--mode', 'short-pe', '--algorithm', 'fm-seed-extend-anchored',
            '--reference', ref, '--index', mapme_adapter.INDEX, '--manifest', mapme_adapter.MANIFEST,
            '--out', mapme_adapter.OUTPUT, '--mate-rescue', 'orphan-only', '--pair-ranking', 'as-coordinate',
            '--seed-length', '21', '--seed-step', '10', '--flank', '32', '--occurrence-limit', '16',
            '--accelerator', 'cpu', '--window-dp-backend', 'auto', '--mapq-policy', 'calibrated',
            '--mapq-model', 'builtin', '--mapq-max', '40', '--threads', t, '--resource-policy', 'adaptive',
            *memory], expected=[d/p for p in (mapme_adapter.BAM,mapme_adapter.SUMMARY,mapme_adapter.RUN)])
        sam = str(d/mapme_adapter.BAM)
    elif tool == 'bwa':
        add('index', tool, exe, ['index', '-p', index, ref], expected=[index+'.bwt'])
        for role, reads in [('R1', r1)] + ([('R2', r2)] if pe else []):
            sai = str(d / (role + '.sai'))
            add('aln-'+role, tool, exe, ['aln', '-t', t, '-n', o['max_diff'], '-l', o['seed_length'], index, reads], stdout=sai, expected=[sai])
        args = ['sampe', index, str(d/'R1.sai'), str(d/'R2.sai'), r1, r2] if pe else ['samse', index, str(d/'R1.sai'), r1]
        add('map', tool, exe, args, stdout=sam, expected=[sam])
    elif tool == 'seqmap':
        add('map',tool,exe,[o['mismatches'],d/'inputs/probes.fa',ref,d/'matches.tsv',
                           '/output_all_matches','/allow_insdel:'+str(o['indels'])],expected=[d/'matches.tsv'])
    if tool != 'seqmap':
        add('sort', 'samtools', 'samtools', ['sort', *MAPPED_SORT_INPUT, '-@', max(0,t-1), '-m', str(c['sort_memory_mb'])+'M', '-T', str(d/'sort-tmp'), '-o', bam, sam], expected=[bam])
        add('check', 'samtools', 'samtools', ['quickcheck', '-v', bam])
        add('bam-index', 'samtools', 'samtools', ['index', '-@', max(0,t-1), '-c', bam], expected=[bam+'.csi'])
        add('flagstat', 'samtools', 'samtools', ['flagstat', '-@', max(0,t-1), '-O', 'json', bam], stdout=d/'flagstat.json', expected=[d/'flagstat.json'])
        add('idxstats', 'samtools', 'samtools', ['idxstats', bam], stdout=d/'idxstats.tsv', expected=[d/'idxstats.tsv'])
        add('stats', 'samtools', 'samtools', ['stats', bam], stdout=d/'samtools-stats.txt', expected=[d/'samtools-stats.txt'])
    return plan


def prepare(context_path, config_path, tools_path):
    c, h = context(context_path); cfg = config(config_path); tools = read_json(tools_path)
    if cfg['tool'] == 'mapme':
        mapme_adapter.check_plan_version(tools)
    d = h.root / 'Mapping' / (datetime.now().strftime('%Y%m%d-%H%M%S') + '-' + cfg['tool'] + '-' + uid()[:8])
    require(not (h.root/'Mapping').is_symlink(), 'Mapping не должна быть ссылкой')
    d.mkdir(parents=True); (d/'inputs').mkdir(); (d/'index').mkdir(); (d/'logs').mkdir()
    c['mapping_directory'] = str(d); c['mapping_started_at'] = now(); save(context_path, c)
    sources = {}
    for field in ('reference','r1') + (('r2',) if cfg['mode']=='pe' else ()):
        p = Path(cfg[field])
        if field == 'reference' and cfg['tool'] == 'mapme':
            reference, sources[field] = mapme_adapter.snapshot_reference(p, d/'inputs/reference.fa')
            continue
        stamp = p.stat(); sha = digest(p)
        if field == 'reference':
            if cfg['tool'] == 'seqmap':
                from .seqmap import snapshot_reference
                reference = snapshot_reference(p, d/'inputs/reference.fa')
            else: reference = canonical_reference(p, d/'inputs/reference.fa')
        else:
            role = field.upper()
            canonical_reads(p, d/f'inputs/{role}.fastq', cfg['mode']=='pe', preserve=cfg['tool']=='seqmap')
        require((stamp.st_size,stamp.st_mtime_ns)==(p.stat().st_size,p.stat().st_mtime_ns) and digest(p)==sha, 'Вход изменился во время подготовки')
        sources[field] = {'path': str(p), 'sha256': sha, 'size_bytes': stamp.st_size}
    manifest = {'schema_version':'1.0.0','dataset_id':uid(),'mode':cfg['mode'],
                'roles': {'R1':str(d/'inputs/R1.fastq'), 'R2':str(d/'inputs/R2.fastq')} if cfg['mode']=='pe' else {'SE':str(d/'inputs/R1.fastq')}}
    save(d/'dataset.json', manifest); stats = count_dataset(d/'dataset.json')
    require(stats['total_reads'] > 0, 'Нет прочтений для картирования')
    save(d/'counts.json', stats)
    if cfg['tool'] != 'mapme':
        reference['normalized_sha256'] = digest(d/'inputs/reference.fa')
    split = None
    if cfg['tool'] == 'mapme':
        mapme_adapter.write_manifest(d, 'inputs/R1.fastq', 'inputs/R2.fastq', cfg['sample_id'], 'unknown', 'RG1')
    if cfg['tool'] == 'seqmap':
        from .seqmap import prepare_reads
        split = prepare_reads(d, cfg, stats, reference, tools['seqmap'])
        save(d/'requested-config.json', read_json(config_path))
    plan = {'schema_version':'1.0.0','ngsme_version':NGSME_VERSION,'settings':cfg,'sources':sources,'reference':reference,
            'tools':tools,'counts':stats,'directory':str(d),'commands':commands(cfg,d,tools)}
    if split:
        plan['seqmap_input'] = {'manifest':'seqmap-input.json','manifest_sha256':digest(d/'seqmap-input.json')}
    save(d/'mapping-plan.json', plan)
    step = uid()
    inputs = [d/'mapping-plan.json', d/'counts.json', d/'dataset.json'] + sorted((d/'inputs').iterdir())
    if split: inputs += [d/'seqmap-input.json', d/'requested-config.json']
    aids = [register(h,c,artifact(h.root,p,kind='mapping.input')) for p in inputs]
    execution = {'argv':['bash', str(h.root.parent.parent/'ngsme.sh'), '--map', '--project', h.root.name, '--config', str(Path(config_path).resolve())], 'cwd':{'type':'project_relative','path':d.relative_to(h.root).as_posix()},
                 'tool_name':cfg['tool'],'tool_version':tools[cfg['tool']]['version'], 'started_at':now(),'finished_at':None,
                 'exit_code':None,'log_artifact_ids':[],'environment_artifact_id':None}
    emit(h,c,'step.started',{'step_key':'reads.mapping','sample_id':cfg['sample_id'],'input_artifact_ids':aids,
         'input_dataset_ids':[],'depends_on_step_ids':[],'retry_of':None,'planned_execution':execution},step)
    c['mapping']={'step_id':step,'execution':execution,'plan_sha256':digest(d/'mapping-plan.json')}
    save(context_path,c)
    return d


ALREADY_RUN = 'Этот план уже запускался. Создайте новый план картирования.'


def ensure_unpublished(directory):
    require(not any((directory/name).exists() for name in ('mapping-report.json', 'mapping-report.txt')),
            ALREADY_RUN)


def claim(path):
    try:
        path.touch(exist_ok=False)
    except FileExistsError as exc:
        raise HistoryError(ALREADY_RUN) from exc


def load_plan(context_path):
    c,h=context(context_path); d=Path(c['mapping_directory']); path=d/'mapping-plan.json'
    require(c.get('mapping'), ALREADY_RUN)
    require(digest(path)==c['mapping']['plan_sha256'], 'План картирования изменён после подтверждения')
    plan = read_json(path)
    if plan['settings']['tool'] == 'mapme':
        mapme_adapter.check_plan_version(plan.get('tools'))
    if plan.get('seqmap_input'):
        require(digest(d/'seqmap-input.json')==plan['seqmap_input']['manifest_sha256'],'План входов SeqMap изменён')
    return c,h,d,plan


def resource_budget(directory, plan, *, use_gem_index=False, previous=None):
    """Budget the frozen inputs at execution time, including single-command plans."""
    settings = plan['settings']
    tool = settings['tool']
    count = len(plan['jobs']) if 'jobs' in plan else 1
    requested = settings.get('parallel_jobs') if 'jobs' in plan else 1
    stage = 'post_index' if use_gem_index or previous is not None else 'preflight'
    report = dict(stage=stage, mapper=tool, requested_parallel_jobs=requested)
    if previous is not None:
        report['pre_index'] = previous
    try:
        workers = min(count, integer(requested, 1, 64, 'parallel_jobs'))
        if tool == 'seqmap':
            from .seqmap import memory_budget
            budget = memory_budget(workers, settings['options'].get('available_memory_mb'))
        elif tool == 'mapme':
            from .seqmap import memory_available_bytes
            workers = 1 if 'mapme_group_size' in settings else workers
            available, evidence = memory_available_bytes()
            if previous is not None:
                available = min(available, previous['memory_mb'] * rm.MIB)
                workers = min(workers, previous['parallel_jobs'])
            budget = rm.mapme_batch_budget(workers, available, evidence)
            if previous is not None:
                # Fewer CPU slots must not increase a frozen per-process cap.
                budget['per_process_mib'] = min(budget['per_process_mib'], previous['per_process_mib'])
        else:
            ref = directory/'inputs/reference.fa'
            require(ref.is_file() and ref.stat().st_size and {'threads', 'sort_memory_mb'} <= settings.keys(),
                    'В плане нет данных для расчёта ресурсов. Создайте новый план картирования.')
            index_bytes = None
            if use_gem_index:
                index = directory/'index/reference.gem'
                require(index.is_file() and not index.is_symlink() and index.stat().st_size > 0,
                        'Нет готового индекса GEM3 для расчёта памяти. Создайте новый план картирования.')
                index_bytes = index.stat().st_size
                report['index_bytes'] = index_bytes
            if previous is None:
                budget = rm.batch_policy(tool, count, ref.stat().st_size, settings['threads'],
                                         settings['sort_memory_mb'], requested, index_bytes=index_bytes)
            else:
                budget = rm.refresh(previous, index_bytes=index_bytes)
        if tool in ('mapme', 'seqmap'):
            grouped = 'mapme_group_size' in settings
            threads = settings.get('threads', 1)
            if grouped and previous is not None:
                threads = min(threads, previous['mapper_threads'])
            budget = rm.native_policy(tool, budget, threads, settings.get('sort_memory_mb', 256), grouped=grouped)
    except (HistoryError, OSError) as exc:
        save(directory/'resource-budget.json', dict(report, error=str(exc), evidence=getattr(exc, 'evidence', {})))
        raise
    report.update(budget, workers=budget['parallel_jobs'])
    save(directory/'resource-budget.json', report)
    return budget


def native_argv(cmd, tool, budget):
    """Only SeqMap and MapMe accept the native memory arguments used here."""
    argv = list(cmd['argv'])
    if tool == 'seqmap' and cmd['label'] == 'map':
        argv.append('/available_memory:' + str(budget['per_process_mib']))
    elif tool == 'mapme' and cmd['label'] in ('index', 'inspect', 'map'):
        key = 'per_process_mib' if cmd['label'] == 'map' else 'index_mib'
        argv.extend(['--memory-limit', str(budget[key]) + 'MiB'])
    return argv


def report_budget(directory, report):
    path = directory/'resource-budget.json'
    if not path.is_file():
        return ''
    report['resource_budget_file'] = path.name
    budget = read_json(path)
    decision = budget.get('last_admission', budget)
    if budget.get('error'):
        report['reason'] = budget['error']
        decision = budget.get('evidence', {})
    level = decision.get('memory_level')
    if level:
        report['memory_level'] = level
    if budget.get('error') or level == 'blocked':
        return ''
    warning = decision.get('memory_warning') if level == 'yellow' else None
    if warning:
        report['memory_warning'] = warning
    if 'estimated_job_mb' not in budget:
        return warning or ''
    return ((warning + '\n' if warning else '') +
            f"Заданий одновременно — до {budget['workers']} из {budget['requested_parallel_jobs']}. "
            f"Потоков на задание — {budget['mapper_threads']}. "
            f"Оценка памяти на задание — {budget['estimated_job_mb']} МиБ.")


def command(context_path, index):
    c,h,d,plan=load_plan(context_path)
    integer(index,0,len(plan['commands'])-1,'command index')
    cmd=plan['commands'][index]
    ensure_unpublished(d)
    if cmd['label'] == 'batch':
        from .mapping_batch import check_start
        check_start(d, plan)
    # Bash opens stdout/stderr before starting the worker. Refuse replays here
    # as well as in the worker, including simultaneous requests for the argv.
    require(index >= len(c.get('mapping_commands', [])) and
            not any(os.path.lexists(cmd[key]) for key in ('stdout', 'stderr')), ALREADY_RUN)
    claim(d/f'.mapping-command-{index}')
    argv = cmd['argv']
    # The CLI always emits a batch, even for one input. Older single plans hand
    # out one command at a time and must recheck RAM before a new mapper starts.
    if cmd['label'] in ('index', 'map', 'aln-R1', 'aln-R2'):
        tool = plan['settings']['tool']
        budget = resource_budget(d, plan, use_gem_index=tool == 'gem3-mapper' and cmd['label'] == 'map')
        if tool in ('mapme', 'seqmap'):
            argv = native_argv(cmd, tool, budget)
    for value in [str(d),cmd['prefix'],cmd['stdout'],cmd['stderr'],cmd['label']] + argv:
        sys.stdout.buffer.write(value.encode('utf-8')+b'\0')


def record(context_path,index,rc):
    c,h,d,plan=load_plan(context_path); cmd=plan['commands'][index]
    missing=[p for p in cmd['expected'] if not Path(p).is_file() or not Path(p).stat().st_size]
    effective=rc if rc else (3 if missing else 0)
    c.setdefault('mapping_commands',[]).append({'index':index,'label':cmd['label'],'exit_code':rc,
        'validation_exit_code':effective,'missing_outputs':missing,'finished_at':now()})
    save(context_path,c)
    return effective


def seqmap_statistics(path, total, check=lambda:None):
    import tempfile
    temp = tempfile.NamedTemporaryFile(prefix='ngsme-seqmap-',suffix='.sqlite',delete=False)
    database = Path(temp.name); temp.close()
    db=sqlite3.connect(database)
    # Integer IDs only; sequence strings and large alignment rows are not retained.
    db.execute('CREATE TABLE mapped (id INTEGER PRIMARY KEY)')
    rows=0
    try:
        with Path(path).open(encoding='ascii') as f:
            header=f.readline().strip().split('\t')
            require('probe_id' in [x.lower().replace(' ','_') for x in header] or any('probeid'==x.lower() for x in header), 'SeqMap: неизвестный заголовок таблицы')
            col=next(i for i,x in enumerate(header) if x.lower().replace('_','')=='probeid')
            for line in f:
                check()
                if not line.strip(): continue
                fields=line.rstrip('\n').split('\t')
                require(len(fields)==len(header), 'SeqMap: повреждённая строка таблицы')
                match=re.fullmatch(r'probe([1-9][0-9]*)', fields[col])
                require(match is not None and int(match[1]) <= total, 'SeqMap: неизвестный ID прочтения')
                db.execute('INSERT OR IGNORE INTO mapped VALUES (?)',(int(match[1]),)); rows+=1
        unique=db.execute('SELECT count(*) FROM mapped').fetchone()[0]
    finally:
        db.close()
        database.unlink(missing_ok=True)
    return {'alignment_rows':rows,'reads_with_at_least_one_match':unique,'input_reads':total,
            'reads_with_match_percent':100*unique/total,'paired_mapping':False,'qualities_used':False}


def finish(context_path, rc, reason=''):
    c,h=context(context_path); d=Path(c['mapping_directory']) if c.get('mapping_directory') else None
    if c.get('mapping_batch'):
        from .mapping_batch import finish as finish_batch
        return finish_batch(context_path,rc,reason)
    if d:
        ensure_unpublished(d)
    status='cancelled' if rc in (130,143) else 'failed' if rc else 'succeeded'
    report={'schema_version':'1.0.0','ngsme_version':NGSME_VERSION,'status':status,'exit_code':rc,
            'reason':reason,'commands':c.get('mapping_commands',[]),'metrics':{},
            'limitations':['Процент картирования не доказывает правильность референса или выравнивания.',
                           'MAPQ, дубликаты и вторичные выравнивания автоматически не фильтруются.']}
    if c.get('mapping'):
        _,_,_,plan=load_plan(context_path)
        report.update(settings=plan['settings'],sources=plan['sources'],reference=plan['reference'],input_counts=plan['counts'],tools=plan['tools'])
        if not rc:
            try:
                require(len(report['commands'])==len(plan['commands']) and all(x['validation_exit_code']==0 for x in report['commands']), 'Не все этапы завершены')
                require(digest(d/'inputs/reference.fa')==plan['reference']['normalized_sha256'], 'Изменился снимок референса')
                # Source snapshots must not have been changed by a mapper.
                for role,entry in plan['counts']['files'].items():
                    require(digest(entry['path'])==entry['sha256'],'Изменился снимок входных прочтений: '+role)
                if plan['settings']['tool']=='seqmap':
                    from .seqmap import validate_output
                    merge = validate_output(d)
                    require(merge['status'] == 'verified' and digest(d/'matches.tsv') == merge['matches_sha256'], 'Не подтверждено объединение SeqMap')
                    report['metrics']=seqmap_statistics(d/'matches.tsv',plan['counts']['total_reads'])
                    report['seqmap_execution'] = {'mode':'whole_file'}
                    report['seqmap_merge'] = merge
                else:
                    if plan['settings']['tool'] == 'mapme':
                        report['metrics']['mapme'] = mapme_adapter.verify_output(d, plan['counts']['total_reads'])
                        report['limitations'].append(mapme_adapter.WARNING)
                    report['metrics']['samtools_flagstat']=read_json(d/'flagstat.json')
                    require('QC-passed reads' in report['metrics']['samtools_flagstat'], 'Некорректный flagstat JSON')
                    values=report['metrics']['samtools_flagstat']
                    primary=sum(values[group].get('primary',0) for group in ('QC-passed reads','QC-failed reads'))
                    if primary != plan['counts']['total_reads']:
                        report['limitations'].append('Число первичных записей BAM отличается от числа входных прочтений; flagstat описывает только записи BAM. Некоторые картировщики опускают unmapped-чтения.')
                report['result_files']=['matches.tsv','seqmap-input.json','seqmap-validation.json'] if plan['settings']['tool']=='seqmap' else ['alignments.sam','alignments.sorted.bam','alignments.sorted.bam.csi']
                if plan['settings']['tool'] == 'mapme':
                    report['result_files'] = ['alignments.sorted.bam','alignments.sorted.bam.csi',mapme_adapter.SUMMARY,mapme_adapter.RUN]
            except (HistoryError,OSError,ValueError) as e:
                rc=3; status='failed'; report.update(status=status,exit_code=rc,reason=str(e))
    if d:
        if (d/'seqmap-execution.json').is_file():
            report['seqmap_execution'] = read_json(d/'seqmap-execution.json')
            if rc and report['seqmap_execution'].get('error'):
                report['reason'] = report['seqmap_execution']['error']
        budget_summary = report_budget(d, report)
        save(d/'mapping-report.json',report)
        message=f"Картирование: {status}\n"+f"Причина: {report['reason'] or 'Все запланированные команды завершены, результаты проверены.'}\n"
        if budget_summary:
            message += budget_summary + '\n'
        if report.get('settings'):
            s=report['settings']; message+=f"Программа: {s['tool']}; режим: {s['mode']}; образец: {s['sample_id']}\nОрганизм: {s['organism']}; сборка: {s['assembly']}\n"
        if 'samtools_flagstat' in report['metrics']:
            values=report['metrics']['samtools_flagstat']['QC-passed reads']
            message+=f"Первичных записей SAM/BAM: {values.get('primary','нет данных')}; mapped: {values.get('primary mapped','нет данных')}.\n"
            message+='Подробные показатели: flagstat.json, idxstats.tsv, samtools-stats.txt.\n'
        if 'reads_with_at_least_one_match' in report['metrics']:
            message+=f"Прочтений с совпадением: {report['metrics']['reads_with_at_least_one_match']} / {report['metrics']['input_reads']}\n"
        message+='Каталог: '+str(d)+'\n'+'\n'.join(report['limitations'])+'\n'
        atomic(d/'mapping-report.txt',message.encode('utf-8'))
    if c.get('mapping'):
        current=c['mapping']; step=current['step_id']; ex=current['execution']
        ex.update(finished_at=now(),exit_code=rc)
        # Indexes remain reproducible from the frozen reference/commands. Avoid
        # hashing gigabytes of temporary index files in every history append.
        files=[p for p in d.iterdir() if p.is_file() and not p.name.startswith('.mapping-command-')
               and p.name not in ('mapping-plan.json','counts.json','dataset.json')]
        files+=sorted((d/'logs').glob('*'))
        files+=sorted((d/'chunks').glob('*/*'))
        arts=[artifact(h.root,p,producer=step,kind='execution.log' if p.parent.name=='logs' or p.suffix=='.log' else 'mapping.output') for p in files if p.is_file()]
        ex['log_artifact_ids']=[a['artifact_id'] for a in arts if a['kind']=='execution.log']
        duration=(datetime.fromisoformat(ex['finished_at'].replace('Z','+00:00'))-datetime.fromisoformat(ex['started_at'].replace('Z','+00:00'))).total_seconds()
        emit(h,c,'step.finished',{'status':status,'reason':report['reason'] or 'Индексирование, картирование и проверка результатов; точные argv сохранены в mapping-plan.json.',
             'execution':ex,'duration_seconds':duration,'output_artifacts':arts,'result':None,
             'error':None if not rc else {'code':'MAPPING_FAILED','message':report['reason'] or str(rc),'details':{}},'extensions':{}},step)
        c['selected_artifact_ids']=[a['artifact_id'] for a in arts if a['location']['path'].endswith('mapping-report.json')]
        c.pop('mapping')
    c['run_status']=status; save(context_path,c)
    return rc


def main(argv=None):
    p=argparse.ArgumentParser(description='NGSMe mapping plan/history bridge; processes are run by Bash')
    p.add_argument('action',choices=['config','prepare','command','record','finish'])
    p.add_argument('--context'); p.add_argument('--config'); p.add_argument('--tools')
    p.add_argument('--index',type=int); p.add_argument('--exit-code',type=int,default=0); p.add_argument('--reason',default='')
    a=p.parse_args(argv)
    try:
        if a.action=='config':
            from .mapping_batch import config as batch_config
            print(batch_config(a.config)['tool'])
        elif a.action=='prepare':
            from .mapping_batch import prepare as batch_prepare
            print(batch_prepare(a.context,a.config,a.tools))
        elif a.action=='command': command(a.context,a.index)
        elif a.action=='record': return record(a.context,a.index,a.exit_code)
        elif a.action=='finish': return finish(a.context,a.exit_code,a.reason)
        return 0
    except (HistoryError,AnalyzerError,OSError,UnicodeError,ValueError,KeyError,TypeError,IndexError) as e:
        print('Картирование: '+str(e),file=sys.stderr); return 3


if __name__=='__main__': sys.exit(main())
