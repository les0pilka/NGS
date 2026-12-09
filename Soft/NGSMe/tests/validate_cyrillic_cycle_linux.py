"""Run real Cutadapt -> HISAT2 or HISAT-3N -> FreeBayes through the Russian terminal UI.

Linux: run with the Analyzer Python matching --source and a real tool inventory.
Only a newly created test directory is used; the main installation is never modified.
"""
import argparse
import fcntl
import json
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import time

from validate_cutadapt_hisat3n_freebayes_linux import prepare
from validate_full_cycle_ui_linux import Terminal
from verify_cutadapt_hisat3n_freebayes import calls


def read(path):
    return json.loads(path.read_text(encoding='utf-8'))


def save(path, data):
    path.write_text(json.dumps(data, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--source', type=Path, required=True)
    ap.add_argument('--inventory', type=Path, required=True)
    ap.add_argument('--work', type=Path, required=True, help='new evidence directory')
    ap.add_argument('--mapper', choices=('hisat2','hisat-3n'), default='hisat-3n')
    ap.add_argument('--conversion-status', choices=('confirmed','none','unknown'),
                    help='exercise an explicit HISAT-3N library protocol selection')
    ap.add_argument('--check-live', action='store_true', help='check live stages while an older NGSMe holds its former mapping lock')
    ap.add_argument('--verify-only', action='store_true', help='inspect the saved results without rerunning the workflow')
    ap.add_argument('--bqsr', action='store_true', help='include GATK training and application using a local known-sites VCF')
    ap.add_argument('--unicode-tools', action='store_true', help='also select the three tool environments through Cyrillic paths')
    args = ap.parse_args()
    if args.conversion_status and args.mapper != 'hisat-3n':
        ap.error('--conversion-status requires --mapper hisat-3n')
    source, work = args.source.resolve(), args.work.resolve()
    if args.verify_only:
        return verify(work)
    work.mkdir(parents=True, exist_ok=False)
    root = work / 'Учебная программа NGSMe'
    root.mkdir()
    for name in ('ngsme.sh', 'README.md'):
        shutil.copy2(source/name, root/name)
    for name in ('lib', 'docs'):
        shutil.copytree(source/name, root/name)
    home = root/'app-data'
    home.mkdir()
    rows = [line.split('\t') for line in args.inventory.read_text().splitlines()]
    actual_mapper = 'hisat2' if args.conversion_status in ('none','unknown') else args.mapper
    if args.unicode_tools:
        aliases = work/'Окружения программ'
        aliases.mkdir()
        for row in rows:
            if len(row) >= 3 and row[0] in ('cutadapt',actual_mapper,'freebayes'):
                link = aliases/row[0]
                link.symlink_to(Path(row[-1]).resolve(strict=True), target_is_directory=True)
                row[-1] = str(link)
    (home/'tools.tsv').write_text(''.join('\t'.join(row)+'\n' for row in rows), encoding='utf-8')
    project = root/'projects'/'Проверка цепочки'
    raw, ref = project/'FastQ', project/'FASTA'
    raw.mkdir(parents=True); ref.mkdir()
    with tempfile.TemporaryDirectory(dir=work) as scratch:
        scratch = Path(scratch)
        cases = prepare(scratch, scratch/'fixture')
        src = Path(cases['native'])
        cfg = read(src/'config.json')
        cfg['mapper'] = args.mapper
        if args.mapper == 'hisat2':
            cfg['mapping_options'] = {}  # ordinary DNA: no conversion parameters
        elif args.conversion_status:
            cfg['mapping_options'] = {'conversion_status': args.conversion_status}
            if args.conversion_status == 'confirmed':
                cfg['mapping_options']['base_change'] = 'C,T'
        for mate in (1, 2):
            shutil.copy2(src/'FastQ'/f'CONTROL_L001_R{mate}_001.fastq.gz', raw/f'Дорожка 1_R{mate}_001.fastq.gz')
        refpath, adapters = ref/'Контроль генома.fa', ref/'Адаптеры набора.fa'
        shutil.copy2(cfg['reference'], refpath)
        shutil.copy2(cfg['metadata']['adapter_fasta'], adapters)
        cfg['reference'] = str(refpath)
        cfg['metadata']['adapter_fasta'] = str(adapters)
        if args.bqsr:
            sites = ref/'Известные варианты.vcf'
            shutil.copy2(cfg['known_sites'][0], sites)
            cfg.update(known_sites=[str(sites)], bqsr='required')
        else:
            cfg.update(known_sites=[], bqsr='skip')
        cfg['save_space'] = True
        cfg['resources'].update(cpu=2, memory_mb=3072)
        truth = read(scratch/'fixture'/'truth.json')['genetic']
    save(project/'Параметры.json', cfg)
    save(work/'truth.json', truth)
    print('Evidence:', work, flush=True)
    lock = (home/'.mapping-processes.lock').open('a+b')
    term = Terminal(root, 30, 120)
    started = time.monotonic()
    seen = {}
    def expect(message, timeout=240):
        term.wait(message, timeout=timeout)
        seen[message] = round(time.monotonic()-started, 2)
        print('screen:', message, seen[message], flush=True)
    try:
        term.answer('Введите цифру и нажмите Enter', '3')
        term.answer('Номер проекта:', '1')
        term.answer('Выберите действие:', '6')
        term.answer('Выбор:', '2')
        term.answer('Путь к JSON настроек:', str((project/'Параметры.json').relative_to(root)))
        expect('ПЛАН ПОЛНОГО ЦИКЛА')
        if args.check_live:
            fcntl.flock(lock, fcntl.LOCK_EX)
        term.answer('Действие:', '2')
        expect('Последние сообщения')
        if args.check_live:
            expect('Открытие запуска', 15)
            expect('Дорожка 1_R1_001.fastq.gz')
            expect('Триммирование (cutadapt)')
            expect(f'Подготовка референса ({actual_mapper})')
            expect('Коллинг вариантов (freebayes)')
        expect('Нажмите любую клавишу', 480)
        screen = bytes(term.data).decode('utf-8', errors='replace')
        latest = screen.rsplit('\x1b[2J', 1)[-1]
        if '[OK] Завершено' not in latest:
            raise AssertionError('Workflow failed: ' + ' '.join(re.sub(r'\x1b\[[\d;?]*[a-zA-Z]', '\n', latest).split())[-1000:])
        term.send('')
        term.answer('Выберите действие:', '0')
        term.answer('Номер проекта:', '0')
        term.answer('Введите цифру и нажмите Enter', '0')
        term.exited()
    finally:
        lock.close()
        (work/'terminal.ansi').write_bytes(term.data)
        save(work/'screen-timing.json', seen)
        term.close()
    verify(work)


def verify(work):
    root = work/'Учебная программа NGSMe'
    project = root/'projects'/'Проверка цепочки'
    inventory = {x[0]: Path(x[-1]) for x in (l.split('\t') for l in (root/'app-data'/'tools.tsv').read_text().splitlines()) if len(x)>=3}
    truth = read(work/'truth.json')
    seen = read(work/'screen-timing.json')
    results, = (project/'Results').glob('*/manifest.json')
    result = read(results); bam = results.parent/result['bam']
    sam = str(inventory['samtools']/'bin/samtools')
    subprocess.run([sam,'quickcheck','-v',str(bam)],check=True)
    mapped = int(subprocess.check_output([sam,'view','-c','-F','0x904',str(bam)]))
    assert mapped > 0 and int(subprocess.check_output([sam,'view','-c','-f','4',str(bam)])) == 0
    vcf = results.parent/result['vcf'][0]
    ref = project/'FASTA'/'Контроль генома.fa'
    records = calls(str(inventory['bcftools']/'bin/bcftools'), vcf, ref)
    alleles = {(v['chrom'],v['pos'],v['ref'],v['alt']):v['gt'] for v in records}
    assert alleles == {('ctrl',pos,r,a):gt for pos,r,a,gt in truth}, (alleles,truth)
    run = project/'runs'/result['run_id']
    resolution, = run.glob('qc/*/resolution.json')
    assert read(resolution)['status']=='run', 'Cutadapt must actually run'
    summary = read(run/'run_summary.json')
    assert summary['status']=='succeeded', summary
    config = read(project/'Параметры.json')
    if config['known_sites']:
        assert 'ApplyBQSR' in result['bam_processing']
    assert (results.parent/result['bai']).is_file()
    for extension in ('*.pdf','*.docx'):
        assert any(p.stat().st_size for p in (results.parent/'reports').glob(extension)), extension
    plan = read(run/'genome-plan.json')
    status = config.get('mapping_options',{}).get('conversion_status')
    mapper = 'hisat2' if status in ('none','unknown') else config['mapper']
    assert plan['mapper'] == mapper
    if status:
        assert plan['requested_mapper'] == config['mapper'] and plan['conversion_status'] == status, plan
    for tool in ('cutadapt',mapper,'freebayes'):
        assert plan['tools'][tool]['prefix'] == str(inventory[tool]), ('tool environment not exercised', tool)
    index, = (s for s in read(run/'mapping/reference/commands.json') if s['label']=='Mapper index')
    lane_commands, = run.glob('mapping/jobs/*/commands.json')
    align, = (s for s in read(lane_commands) if s['label'].startswith('Mapping →'))
    for cmd, binary in ((index,mapper+'-build'),(align,mapper)):
        assert cmd['exit_codes'] == [0]*len(cmd['pipeline']), cmd
        argv = cmd['pipeline'][0]
        assert str(inventory[mapper]/'bin'/binary) in argv, argv
        assert ('--base-change' in argv) == (mapper=='hisat-3n'), argv
        if mapper=='hisat-3n':
            assert argv[argv.index('--base-change')+1] == config['mapping_options']['base_change'], argv
    assert '--no-spliced-alignment' in align['pipeline'][0]
    stats = read(run/'mapping/combined/verification.json')
    assert stats['input_reads'] == mapped == stats['primary_mapped'], stats
    save(work/'verified.json', dict(requested_mapper=config['mapper'], mapper=mapper, conversion_status=plan.get('conversion_status'),
                                    mapper_version=plan['tools'][mapper]['version'].splitlines()[0],
                                    mapped_primary=mapped, input_to_mapper=stats['input_reads'], vcfs=len(result['vcf']),
                                    called=len(records), matched=len(truth), bam=str(bam), vcf=str(vcf), run=str(run), screen=seen))
    print('VERIFIED', mapped, 'mapped primary reads,', len(truth), 'known genotypes', flush=True)


if __name__=='__main__':
    main()
