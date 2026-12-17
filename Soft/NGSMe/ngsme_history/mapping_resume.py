"""Durable verified leaves and disjoint merge roots of a full-cycle run."""
from dataclasses import dataclass, field
import os
from pathlib import Path
import re

from . import checkpoints, mapme_adapter, mapme_groups
from .io import read_json
from .validation import require

MERGE_PREFIX = 'merge.M'
INDEX_DIR = 'mapping/reference/work/index'
# Only adapters with separate build and read commands. GraphMap and NextGenMap
# may create caches next to the FASTA during alignment.
PRIVATE_INDEX = {'minimap2', 'bwa', 'hisat2', 'hisat-3n', 'dragmap', 'mapme'}


def _seal_private(path):
    # Never chmod a symlink target or a file shared with another directory.
    fd = os.open(path, os.O_RDONLY | os.O_NOFOLLOW)
    try:
        info = os.fstat(fd)
        require(info.st_nlink == 1, 'Файл индекса больше не принадлежит только этому запуску')
        os.fchmod(fd, info.st_mode & ~0o222)
    finally:
        os.close(fd)


def index_identity(plan):
    tool = plan['mapper']
    if not checkpoints.enabled(plan) or tool not in PRIVATE_INDEX or plan.get('mapme_index'):
        return None
    info = plan['tools'].get(tool, {})
    if not info.get('prefix') or not info.get('command'):
        return None
    executable = Path(info['prefix'])/'bin'/info['command']
    programs = [executable]
    if tool in ('hisat2', 'hisat-3n'):
        for suffix in ('-build*', '-align*'):
            programs.extend(executable.parent.glob(executable.name + suffix))
    return dict(mapper=tool, version=info.get('version'), options=plan['profile'].get('options', {}),
                programs={p.name: checkpoints.fingerprint(p) for p in programs if p.is_file()},
                reference=checkpoints.fingerprint(plan['inputs']['reference']))


def save_index(root, plan, identity):
    """Seal only fresh private files written by the successfully completed builder."""
    folder = root/INDEX_DIR
    if folder.resolve() != folder or not identity['programs']:
        return None
    files = []
    for path in folder.rglob('*'):
        if path.is_symlink():
            return None
        if not path.is_dir():
            if not path.is_file() or path.stat().st_nlink != 1:
                return None
            files.append(path)
    if not files:
        return None
    if plan['mapper'] == 'mapme':
        base = folder.parent/mapme_adapter.INDEX
        if base/'COMPLETE' not in files or base/'metadata.json' not in files:
            return None
        require(read_json(base/'metadata.json').get('reference_sha256') == plan['mapme_reference_sha256'],
                'Индекс MapMe относится к другому FASTA')
    require(index_identity(plan) == identity, 'Картировщик или референс изменился при создании индекса')
    for path in files:
        _seal_private(path)
    return checkpoints.save(root, 'mapper-index', sorted(files), identity)


@dataclass
class Part:
    bam: Path
    groups: set
    records: int
    input_reads: int = 0
    primary_mapped: int = 0
    datasets: dict = field(default_factory=dict)


def dataset_id(selection):
    # QC history gives a restored dataset a fresh ID in every attempt.
    return selection.get('origin_dataset_id', selection['dataset_id'])


def _reports(mapping, mapper, groups):
    required = set()
    optional = set()
    for gid in groups:
        work = mapping/'jobs'/gid/'work'
        optional.add(work/'mapper-summary.txt')
        if mapper == 'seqmap':
            required.update((work/'native/alignment-summary.json', work/'native/calibrated/report.json'))
        elif mapper == 'mapme':
            required.update((work/mapme_adapter.RUN, work/mapme_adapter.SUMMARY))
    return required, optional


def reports(mapping, mapper, groups):
    """Every merged BAM keeps the reports of its lanes, even after leaf retirement."""
    required, optional = _reports(mapping, mapper, groups)
    return sorted(required | {p for p in optional if p.is_file()})


def save(root, plan, part):
    # Grouped MapMe leaves are provisional until its native group report is checked.
    if not checkpoints.enabled(plan) or 'mapme_group_size' in plan:
        return None
    require(part.datasets.keys() == part.groups, 'Не все дорожки BAM привязаны к данным QC')
    prefix = 'lane.' if len(part.groups) == 1 else 'merge.'
    files = [part.bam, Path(str(part.bam) + '.bai'), *reports(root/'mapping', plan['mapper'], part.groups)]
    data = dict(mapper=plan['mapper'], sample=plan['sample_id'], datasets=part.datasets,
                records=part.records, input_reads=part.input_reads, primary_mapped=part.primary_mapped)
    return checkpoints.save(root, prefix + part.bam.parent.name, files, data)


def _part(root, plan, selections, key, marker):
    data = marker['data']
    error = 'Некорректная контрольная точка картирования ' + key
    require(isinstance(data, dict) and data.get('mapper') == plan['mapper']
            and data.get('sample') == plan['sample_id'] and isinstance(data.get('datasets'), dict), error)
    groups = set(data['datasets'])
    require(groups and groups <= selections.keys() and all(
        re.fullmatch(r'J[0-9]{4,}', gid) and data['datasets'][gid] == dataset_id(selections[gid])
        for gid in groups), 'Другой набор прочтений QC для контрольной точки ' + key)
    require(all(type(data.get(k)) is int and data[k] >= 0 for k in ('records', 'input_reads', 'primary_mapped'))
            and data['input_reads'] == sum(selections[g]['read_count'] for g in groups)
            and data['primary_mapped'] <= min(data['input_reads'], data['records']), error)
    if key.startswith(MERGE_PREFIX):
        require(len(groups) > 1, error)
        bam = root/'mapping/merges'/key.split('.')[1]/'merged.bam'
    else:
        require(groups == {key[len('lane.'):]}, error)
        bam = root/'mapping/jobs'/key[len('lane.'):]/'reads.bam'
    required, optional = _reports(root/'mapping', plan['mapper'], groups)
    required.update((bam, Path(str(bam) + '.bai')))
    files = {root/p for p in marker['files']}
    require(required <= files <= required | optional, error)
    return Part(bam, groups, data['records'], data['input_reads'], data['primary_mapped'], data['datasets'])


class Recovery:
    """Validate first, then restore into a fresh tree without modifying the source."""

    def __init__(self, root, plan, selections, check):
        self.root = root
        self.source = checkpoints.source_for(root, plan) if checkpoints.enabled(plan) else None
        self.covered = set()
        self.parts = []
        self.counter = 0
        self.mapme_previous = plan.get('mapme_resume_from')
        if self.source is None:
            return
        if 'mapme_group_size' in plan:
            previous = self.source/'mapping'
            if (previous/mapme_groups.JOURNAL).is_file():
                require(previous.resolve() == previous, 'Недопустимый каталог для продолжения MapMe')
                self.mapme_previous = str(previous)
            return
        jobs = {job['id'] for job in plan['jobs']}
        require(selections.keys() == jobs, 'Набор дорожек QC расходится с планом картирования')
        # Merge numbers increase strictly. A durable parent precedes removal
        # of either child, so an interruption can leave both generations.
        merges = checkpoints.keys(self.source, 'merge.')
        require(all(re.fullmatch(r'merge\.M[0-9]{5,}', key) for key in merges),
                'Некорректный идентификатор слияния BAM')

        def number(key):
            return int(key[len(MERGE_PREFIX):])

        for key in sorted(merges, key=number, reverse=True):
            check()
            self.counter = max(self.counter, number(key))
            # Avoid hashing every retired generation of the same records. Only
            # disjoint roots may enter the pool, and each must pass a full load.
            marker = checkpoints.describe(self.source, key)
            require(marker is not None, 'Контрольная точка слияния исчезла при проверке')
            part = _part(root, plan, selections, key, marker)
            if part.groups & self.covered:
                require(any(part.groups < parent.groups for parent, _ in self.parts),
                        'Контрольные точки слияния BAM пересекаются')
                continue
            verified = checkpoints.load(self.source, key, missing_ok=plan['save_space'])
            if verified is None:
                continue
            require(verified == marker, 'Контрольная точка слияния изменилась при проверке')
            self.parts.append((part, marker))
            self.covered.update(part.groups)
        for gid in sorted(jobs - self.covered):
            check()
            key = 'lane.' + gid
            marker = checkpoints.load(self.source, key, missing_ok=plan['save_space'])
            if marker is not None:
                self.parts.append((_part(root, plan, selections, key, marker), marker))
                self.covered.add(gid)

    def restore(self, check):
        for part, marker in self.parts:
            check()
            checkpoints.restore(self.source, self.root, marker)
            checkpoints.save(self.root, marker['key'],
                             [self.root/p for p in marker['files']], marker['data'])
            yield part

    def restore_reference(self):
        """The remaining merge verifications need the ordered dictionary, not the mapper index."""
        relative = 'mapping/reference/work/inputs/reference.fa.fai'
        marker = checkpoints.load(self.source, 'mapping-reference')
        require(marker is not None and set(marker['files']) == {relative},
                'Не найден проверенный словарь референса для слияния BAM')
        checkpoints.restore(self.source, self.root, marker)
        checkpoints.save(self.root, 'mapping-reference', [self.root/relative])
        return self.root/relative

    def restore_index(self, identity):
        marker = checkpoints.load(self.source, 'mapper-index')
        if marker is None:
            return None
        require(marker['data'] == identity and all(
            p.startswith(INDEX_DIR + '/') and not ((self.source/p).stat().st_mode & 0o222)
            for p in marker['files']), 'Не совпадают картировщик, референс или файлы индекса')
        self.restore_reference()
        checkpoints.restore(self.source, self.root, marker)
        files = [self.root/p for p in marker['files']]
        for path in files:
            # restore() may copy across filesystems instead of linking.
            if path.stat().st_mode & 0o222:
                _seal_private(path)
        return checkpoints.save(self.root, 'mapper-index', files, identity)
