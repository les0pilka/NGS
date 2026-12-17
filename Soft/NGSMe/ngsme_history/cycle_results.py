"""Publish complete run products atomically without making a second large BAM on the same filesystem."""
from pathlib import Path
import shutil
import tempfile

from . import bridge,cycle,mapme_adapter,mapme_groups
from .io import atomic,digest,encoded,local_path,read_json
from .quality_run import link_or_copy
from .validation import require


def fastqc_groups(run, jobs):
    groups={}
    for job in jobs:
        lane=run/'qc'/job['id']
        for phase,sub in [('raw','baseline'),('trimmed','main/post')]:
            files=sorted((lane/sub/'fastqc').glob('*_fastqc.zip'))
            if files: groups[lane.name+'-'+phase]=files
    return groups


def native_report_groups(run, plan):
    """Collect supported trimmer/aligner reports for the jobs in this frozen plan."""
    groups = {}
    fastq = Path(plan['project'])/'FastQ'
    patterns = {'fastp': ('*/*.json',), 'cutadapt': ('*/*.json',),
                'trim-galore': ('*/*.trim-galore/*_trimming_report.txt', '*/*.trim-galore/*.json'),
                'trimmomatic': ('*/*.summary.txt',)}
    for job in plan['jobs']:
        source = Path(job['roles'].get('R1') or job['roles']['SE']).relative_to(fastq)
        folder = run/'qc'/job['id']/'main'/'reports'
        trimmer = plan['trimmer']
        reports = sorted(p for pattern in patterns.get(trimmer, ()) for p in folder.glob(pattern) if p.is_file())
        if reports:
            groups[str(Path('Trimming')/source/trimmer)] = reports
        summary = run/'mapping'/'jobs'/job['id']/'work'/'mapper-summary.txt'
        if summary.is_file():
            groups[str(Path('Mapping')/source/plan['mapper'])] = [summary]
    return groups


def mapme_reports(run, plan):
    if plan['mapper'] != 'mapme':
        return []
    fastq = Path(plan['project'])/'FastQ'
    return [(Path(job['roles']['R1']).relative_to(fastq),Path(job['roles']['R2']).relative_to(fastq),
             run/'mapping'/'jobs'/job['id']/'work') for job in plan['jobs']]


def multiqc_input_groups(groups, plan):
    """Stage reports by FASTQ directory and phase. Keep the internal QC scopes for history."""
    raw = Path(plan['project']) / 'FastQ'
    by_folder = {}
    output = dict(groups)
    for job in plan['jobs']:
        source = Path(next(job['roles'][role] for role in ('R1','SE') if role in job['roles']))
        relative = source.relative_to(raw)
        for phase in ('raw', 'trimmed'):
            files = output.pop(job['id'] + '-' + phase, [])
            if files:
                folder = relative.parent / ('FastQ-' + phase)
                by_folder.setdefault(folder, []).append((source.name, files))
    for folder, batches in by_folder.items():
        names = [p.name for _, files in batches for p in files]
        if len(names) == len(set(names)):
            output[str(folder)] = [p for _, files in batches for p in files]
        else:
            # Some trimmers use the same output basename in separate batches.
            for source_name, files in batches:
                output[str(folder.parent / source_name / folder.name)] = files
    return output


def publish(context,run,bam,call,multi,qualimap,metrics,table,assessment,mapme=()):
    c,h=bridge.context(context)
    results=local_path(h.root,'Results')
    require(not (h.root/'Results').is_symlink(),'Results должен быть каталогом проекта')
    results.mkdir(exist_ok=True)
    target=results/c['run_id']
    require(not target.exists(),'Результаты этого запуска уже опубликованы')
    sources={Path('final.bam'):bam,Path('final.bam.bai'):Path(str(bam)+'.bai')}
    report=read_json(call/'report.json')
    require(report['status']=='succeeded' and report['results'],'Отсутствуют проверенные результаты коллера')
    for path in (call/'results').iterdir():
        if path.is_file(): sources[Path(path.name)]=path
    reportdir=Path('reports')
    for dest,source in [('Qualimap',qualimap),('MultiQC',multi)]:
        for f in source.rglob('*'):
            if f.is_file(): sources[reportdir/dest/f.relative_to(source)]=f
    sources[reportdir/'MarkDuplicates'/metrics.name]=metrics
    if table: sources[reportdir/'BaseRecalibration'/table.name]=table
    sources[reportdir/assessment.name]=assessment
    for name in ('report.json','commands.json','execution.log'):
        if (call/name).is_file(): sources[reportdir/'VariantCalling'/name]=call/name
    for f in (run/'qc').rglob('*'):
        if not f.is_file(): continue
        rel=f.relative_to(run/'qc')
        if 'reads' in rel.parts: continue
        if ('fastqc' in rel.parts or 'analysis' in rel.parts or 'comparison' in rel.parts or
            'reports' in rel.parts or f.name in ('counts.json','resolution.json')):
            sources[reportdir/'Reads'/rel]=f
    for f in (run/'mapping').glob('jobs/*/work/mapper-summary.txt'):
        sources[reportdir/'Mapping'/f.parent.parent.name/f.name]=f
    for r1,_,work in mapme:
        for native in (work/mapme_adapter.RUN, work/mapme_adapter.SUMMARY):
            sources[reportdir/'Mapping'/'MapMe'/r1/native.name] = native
    for f in (run/'mapping/timeline.jsonl',run/'mapping/combined/verification.json',
              run/'mapping'/mapme_groups.JOURNAL,run/'genome-plan.json'):
        if f.is_file(): sources[reportdir/'Mapping'/f.name]=f
    html = Path('reports/MultiQC/multiqc_report.html')
    require(html in sources, 'Отсутствует итоговый HTML MultiQC')
    cycle.start_step(context,'results.publish',[bam,*[call/'results'/s for s in report['results']],assessment,sources[html]])
    staging=Path(tempfile.mkdtemp(dir=results,prefix='.'+c['run_id']+'-'))
    stage=staging/'run'
    try:
        for relative,source in sorted(sources.items()):
            link_or_copy(source,stage/relative)
        manifest=dict(schema_version='1.0.0',run_id=c['run_id'],sample_id=c['sample_id'],bam='final.bam',bai='final.bam.bai',
                      vcf=sorted(report['results']),multiqc=html.as_posix(),reports=sorted(f.as_posix() for f in sources if f.parts[0]=='reports'),
                      bam_processing=['exclude_unmapped_0x4','MarkDuplicates']+(['BaseRecalibrator','ApplyBQSR'] if table else []))
        if mapme:
            # Reuse the interpretation saved with this BAM, including historical MapMe runs.
            verification = run/'mapping/combined/verification.json'
            if verification.is_file():
                manifest['mapping_quality_warning'] = read_json(verification)['warning']
        manifest['files']={rel.as_posix():{'bytes':(stage/rel).stat().st_size,'sha256':digest(stage/rel)} for rel in sorted(sources)}
        atomic(stage/'manifest.json',encoded(manifest,True))
        latest=staging/'multiqc_report.html'
        # The public copy can be replaced or edited without modifying archived runs.
        shutil.copyfile(stage/html,latest)
        stage.rename(target)
        try:
            latest.replace(results/latest.name)
        except OSError:
            target.rename(stage)
            raise
    finally:
        shutil.rmtree(staging)
    event=cycle.finish_step(context,'succeeded','Итоговые файлы опубликованы в Results',
                            [target/'manifest.json',target/'final.bam',target/'final.bam.bai',target/html,*[target/f for f in sorted(report['results'])]],
                            extensions={'ngsme.results':{'directory':target.relative_to(h.root).as_posix(),
                                        'report_count':len(manifest['reports']),'bam_processing':manifest['bam_processing']}})
    c,h=bridge.context(context)
    names={'final.bam',*report['results']}
    c.update(genome_results=str(target),genome_bam=str(target/'final.bam'),genome_call=str(call),
             selected_artifact_ids=[a['artifact_id'] for a in event['payload']['output_artifacts']
                                    if Path(a['location']['path']).name in names],run_status='succeeded')
    bridge.save(context,c)
    return target
