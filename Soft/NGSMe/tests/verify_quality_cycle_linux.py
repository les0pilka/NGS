"""Independently check one published genome run using its native BAM and VCF.
Usage: python tests/verify_quality_cycle_linux.py PROJECT [--run-id UUID] [--output evidence.json]
"""
import argparse
from collections import Counter
import csv
import gzip
import json
from pathlib import Path
import subprocess
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from ngsme_history.io import digest,read_json
from ngsme_history.writer import History


def verify(project,rid=None):
    hist=History(project)
    state=hist.read(verify=True)[0]
    valid=[r for r,e in state.runs.items() if e['payload']['mode']=='full_cycle' and
           r in state.closed_runs and (project/'Results'/r/'manifest.json').is_file()]
    rid=rid or valid[-1]
    out=project/'Results'/rid
    manifest=read_json(out/'manifest.json')
    work=project/'runs'/rid
    plan=read_json(work/'genome-plan.json')
    run_steps={k:e for k,e in state.steps.items() if e['run_id']==rid}
    steps={v['payload']['step_key']:(k,state.finished[k]['payload']) for k,v in run_steps.items()}
    for key in ('qc.markduplicates','qc.qualimap','variants.call','qc.multiqc','qc.interpret_alignment','results.publish'):
        assert steps[key][1]['status']=='succeeded',key
    for key in ('qc.bqsr.train','qc.bqsr.apply'):
        assert steps[key][1]['status']==('succeeded' if plan['known_sites'] else 'skipped'),key
    assert steps['variants.call'][0] in run_steps[steps['qc.multiqc'][0]]['payload']['depends_on_step_ids']
    for name,expected in manifest['files'].items():
        assert (out/name).stat().st_size==expected['bytes'] and digest(out/name)==expected['sha256'],name
    summary=read_json(work/'run_summary.json')
    assert summary['status']=='succeeded' and not summary['unfinished_step_ids']
    call=Path(summary['calling_directory']); cp=read_json(call/'plan.json')
    source=Path(cp['inputs'].get('tumor',cp['inputs']['bam']))
    final=out/manifest['bam']
    assert digest(source)==digest(final) and ('recalibrated.bam' if plan['known_sites'] else 'marked.bam')==source.name
    sam=plan['tools']['samtools']['executable']
    subprocess.run([sam,'quickcheck','-v',final],check=True)
    flags=json.loads(subprocess.check_output([sam,'flagstat','-O','json',final]))
    records=sum(d['total'] for d in flags.values());dups=sum(d['duplicates'] for d in flags.values())
    if 'exclude_unmapped_0x4' in manifest['bam_processing']:
        assert all(row['mapped']==row['total'] for row in flags.values()),'Found unmapped records in final BAM'
    input_bam=Path(summary['mapping_bam'])
    assert int(subprocess.check_output([sam,'view','-c',input_bam]))==records
    result=read_json(out/'reports/quality-analysis.json')
    sections={s['tool']:s for s in result['sections']}
    assert {'fastqc','qualimap','markduplicates','multiqc'}<=set(sections) and ('bqsr' in sections)==bool(plan['known_sites'])
    raw_qc=[s for s in result['sections'] if s['tool']=='fastqc' and s['scope'].endswith('-raw')]
    assert len(raw_qc)==sum(len(j['roles']) for j in plan['jobs'])
    marked=next(v['value'] for v in sections['qualimap']['metrics'] if v['label']=='Помечено дубликатов')
    qcoverage=next(v['value'] for v in sections['qualimap']['metrics'] if v['label']=='Среднее покрытие референса')
    assert marked==int(subprocess.check_output([sam,'view','-c','-f','1024',final]))
    variant_counts={}
    for name in manifest['vcf']:
        p=out/name
        with (gzip.open(p,'rt') if name.endswith('.gz') else p.open()) as stream:
            variant_counts[name]=sum(1 for line in stream if line.strip() and not line.startswith('#'))
    assert variant_counts==steps['variants.call'][1]['extensions']['ngsme.variant_counts']
    if 'multiqc' in manifest:
        html = out/manifest['multiqc']
        if rid == valid[-1]:
            assert digest(project/'Results/multiqc_report.html') == digest(html)
        tables = list(html.parent.glob('*/multiqc_ngsme_variants.txt'))
        assert len(tables) == 1
        with tables[0].open(encoding='utf-8-sig') as stream:
            counts = {row['Sample'].split(' | ')[-1]:int(row['records']) for row in csv.DictReader(stream,delimiter='\t')}
        assert counts == variant_counts
    peers=[e for e in state.finished.values() if rid in e['payload']['extensions'].get('ngsme.pdf_source',{}).get('run_ids',[])]
    pdfs={}
    for e in peers:
        proof=e['payload']['extensions']['ngsme.pdf_source'];a=e['payload']['output_artifacts'][0]
        path=project/a['location']['path']
        if path.parent==out/'reports':
            assert digest(path)==a['sha256'] and hist.snapshot(proof['snapshot']['last_seq'])==proof['snapshot']
            pdfs[proof['mode']]={'pages':proof['pages'],'path':str(path),'sha256':a['sha256']}
    assert pdfs,'Отсутствуют отчёты, связанные с запуском'
    return dict(version=plan['ngsme_version'],sample=plan['sample_id'],run_id=rid,results_directory=str(out),
                lanes=len(plan['jobs']),known_sites=plan['known_sites'],bam_records=records,duplicate_flags=dups,
                qualimap_mean_coverage=qcoverage,vcf_records=variant_counts,quality_modules=sorted(sections),
                processing=manifest['bam_processing'],verified_files=len(manifest['files']),pdf=pdfs,
                step_status={key:v[1]['status'] for key,v in steps.items()},
                tools={k:v['version'].splitlines()[0] for k,v in plan['tools'].items()})


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('project',type=Path)
    p.add_argument('--run-id')
    p.add_argument('--output',type=Path)
    a=p.parse_args()
    evidence=json.dumps(verify(a.project.resolve(),a.run_id),ensure_ascii=False,indent=2)+'\n'
    if a.output:a.output.write_text(evidence,encoding='utf8')
    print(evidence)
