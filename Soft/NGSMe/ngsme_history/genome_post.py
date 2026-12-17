"""Post-merge stages of the full cycle, including verified restart points."""
from pathlib import Path

from . import bridge, calling, checkpoints, cycle
from .cycle_results import fastqc_groups, mapme_reports, multiqc_input_groups, native_report_groups, publish
from .io import read_json
from .quality_run import QualityRun, link_or_copy, multiqc_table
from .validation import require


class PostSteps:
    """Restore only a contiguous prefix downstream of the recovered combined BAM."""
    def __init__(self, path, root, source):
        self.path, self.root, self.source = path, root, source

    def save(self, key, files, extensions, evidence=()):
        # Ordered outputs are needed by callers unpacking BAM, index and metrics.
        data = {'outputs': [f.relative_to(self.root).as_posix() for f in files], 'extensions': extensions}
        saved = [*files, *evidence]
        if key == 'qc.multiqc':
            # files.txt names the staged source files relative to this working directory.
            sources = self.root/'quality'/key/'work/sources'
            saved.extend(p for p in sources.rglob('*') if p.is_file())
        checkpoints.save(self.root, key, saved, data)

    def restore(self, key, inputs):
        if self.source is None:
            return None
        marker = checkpoints.load(self.source, key)
        if marker is None:
            self.source = None
            return None
        data = marker['data']
        outputs = data.get('outputs')
        prefix = 'calling/' if key == 'calling' else f'quality/{key}/'
        require(isinstance(outputs, list) and outputs and
                all(isinstance(p, str) and p in marker['files'] for p in outputs) and
                all(p.startswith(prefix) for p in marker['files']) and isinstance(data.get('extensions'), dict),
                'Повреждена контрольная точка шага ' + key)
        cycle.start_step(self.path, 'variants.call' if key == 'calling' else key, inputs)
        checkpoints.restore(self.source, self.root, marker)
        files = [self.root/p for p in marker['files']]
        cycle.finish_step(self.path, 'succeeded', 'Восстановлены проверенные результаты запуска ' + self.source.name,
                          files, extensions={**data['extensions'], 'ngsme.resumed_from': self.source.name})
        checkpoints.save(self.root, key, files, data)
        print(f'Восстановлен шаг {key} из запуска {self.source.name}', flush=True)
        return [self.root/p for p in outputs]

    def save_calling(self, directory):
        # VariantCalling lives outside runs/. Preserve its verified products and
        # the original report together so subsequent attempts are self-contained.
        report = read_json(directory/'report.json')
        results = report.get('results')
        require(report.get('status') == 'succeeded' and results, 'Нет проверенных результатов коллинга')
        files = []
        sources = [directory/name for name in ('report.json', 'plan.json', 'commands.json', 'execution.log')
                   if (directory/name).is_file()]
        for name in results:
            require(name == Path(name).name, 'Недопустимое имя результата коллинга')
            product = directory/'results'/name
            sources.append(product)
            sources.extend(p for ext in ('.tbi', '.csi') if (p := product.with_name(name+ext)).is_file())
        for source in sources:
            require(source.is_file() and source.resolve() == source, 'Недоступен файл коллинга ' + str(source))
            dest = self.root/'calling'/source.relative_to(directory)
            link_or_copy(source, dest)
            files.append(dest)
        self.save('calling', files, {
            'ngsme.variant_counts': {name: values['records'] for name, values in results.items()},
            'ngsme.variant_classes': {name: values['variant_classes'] for name, values in results.items()},
        })


def finish(path, root, plan, bam, *, mapping_resumed=False):
    c, h = bridge.context(path)
    resume = None
    if checkpoints.enabled(plan):
        source = checkpoints.source_for(root, plan) if mapping_resumed else None
        resume = PostSteps(path, root, source)
    qc = QualityRun(path, root/'quality', plan['tools'], plan['conda'], plan['resources']['cpu'],
                    plan['resources']['memory_mb'], resume=resume)
    print('MarkDuplicates: пометка дубликатов', flush=True)
    bam, _, metrics = qc.mark(bam)
    table = None
    if plan['known_sites']:
        print('BaseRecalibrator и ApplyBQSR: перекалибровка качеств', flush=True)
        bam, _, table = qc.recalibrate(bam, plan['inputs']['reference'], plan['known_sites'])
    elif plan.get('bqsr_skip_reason'):
        qc.skip_bqsr(plan['bqsr_skip_reason'])
    else:
        qc.skip_bqsr()
    print('Qualimap: оценка BAM для коллера', flush=True)
    qualimap = qc.qualimap(bam)
    call_inputs = dict(plan['inputs'])
    if 'normal_bam' in call_inputs:
        call_inputs.update(tumor=str(bam), bam=call_inputs.pop('normal_bam'))
    else:
        call_inputs['bam'] = str(bam)
    tool = plan['caller']
    print(f'Коллинг вариантов ({tool}): {bam.name} · референс {Path(call_inputs["reference"]).name}', flush=True)
    restored = resume is not None and resume.restore('calling', call_inputs.values()) is not None
    if restored:
        call_dir = root/'calling'
        rc = 0
    else:
        caller = calling.make_plan(h.root, plan['conda'], plan['tools'][tool]['prefix'], plan['tools']['samtools']['prefix'],
                                   tool, plan['calling_options'], call_inputs, plan['sample_id'])
        target = root/'calling-plan.json'
        cycle.write(target, caller)
        rc = calling.execute(path, target)
        call_dir = Path(caller['directory'])
    c, h = bridge.context(path)
    c.update(genome_call=str(call_dir))
    if resume is not None and not rc:
        # A completed standalone caller is only an intermediate step here.
        c.update(run_status='failed', selected_artifact_ids=[])
    bridge.save(path, c)
    if rc:
        return rc
    if resume is not None and not restored:
        resume.save_calling(call_dir)
    groups = fastqc_groups(root, plan['jobs'])
    fastqc_scopes = {p: scope for scope, files in groups.items() for p in files}
    groups.update(native_report_groups(root, plan))
    groups['mapping'] = [qualimap/'genome_results.txt', metrics]
    if table:
        groups['mapping'].append(table)
    print('MultiQC и FastQC Analyzer: отчёты текущего запуска', flush=True)
    mapme = mapme_reports(root, plan)
    multi = qc.multiqc(multiqc_input_groups(groups, plan), calling_report=call_dir/'report.json', mapme_reports=mapme)
    inputs = [('qualimap', qualimap/'genome_results.txt'), ('markduplicates', metrics)]
    if table:
        inputs.append(('bqsr', table))
    inputs.append(('multiqc', multiqc_table(multi)))
    assessment = qc.analyze([*(('fastqc', p) for p in fastqc_scopes), *inputs], fastqc_scopes)
    target = publish(path, root, bam, call_dir, multi, qualimap, metrics, table, assessment, mapme=mapme)
    print('Результаты:', target, flush=True)
    print('Интерактивный отчёт MultiQC:', target.parent/'multiqc_report.html', flush=True)
    return 0
