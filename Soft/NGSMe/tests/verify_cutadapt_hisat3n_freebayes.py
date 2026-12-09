"""Independent FASTQ/BAM/VCF checks for validate_cutadapt_hisat3n_freebayes_linux.py."""
from collections import Counter, defaultdict
import gzip
from pathlib import Path
import re
import subprocess
import sys

from validate_cutadapt_hisat3n_freebayes_linux import read, reverse, save, sha


def check(test, message):
    if not test:
        raise ValueError(message)


def output(*command):
    return subprocess.check_output(command, text=True)


def calls(bcftools, vcf, reference):
    # Independently validate reference alleles, left-normalize indels and parse genotypes.
    run = subprocess.run([bcftools, 'norm', '-f', str(reference), '-c', 'e', '-m', '-any', '-Ov', str(vcf)],
                         text=True, capture_output=True, check=True)
    records = []
    for row in run.stdout.splitlines():
        if row.startswith('#'):
            continue
        chrom, pos, _, ref, alt, _, _, _, fields, sample = row.split('\t')
        gt = dict(zip(fields.split(':'), sample.split(':')))
        records.append(dict(chrom=chrom, pos=int(pos), ref=ref, alt=alt, gt=gt['GT'],
                            dp=int(gt['DP']), ro=int(gt['RO']), ao=int(gt['AO'])))
    return records


def fastq(path):
    opener = gzip.open if path.endswith('.gz') else open
    with opener(path, 'rt') as f:
        for header in f:
            seq, plus, qual = f.readline().strip(), f.readline(), f.readline().strip()
            check(header.startswith('@') and plus.startswith('+') and len(seq) == len(qual), path)
            yield re.sub(r'/[12]$', '', header[1:].split()[0]), seq, qual


def bam_reads(sam, bam, selections, layout=None, prior=None, excluded=0):
    expected = {}
    for group, selected in selections.items():
        for role, path in selected['roles'].items():
            for name, seq, qual in fastq(path):
                key = (name, role)
                check(key not in expected, f'Duplicate FASTQ record {key}')
                expected[key] = (seq, qual, group)
    counts, mapped_roles, positions, pairs = Counter(), Counter(), Counter(), defaultdict(dict)
    prev = 0
    for row in output(sam, 'view', '-F', '2304', bam).splitlines():
        name, flag, chrom, pos, _, cigar, rnext, pnext, _, seq, qual, *tags = row.split('\t')
        flag, pos, pnext = int(flag), int(pos), int(pnext)
        name = re.sub(r'/[12]$', '', name)
        role = 'R1' if flag & 64 else 'R2' if flag & 128 else 'SE'
        original, quality, rg = expected.pop((name, role))
        check('RG:Z:' + rg in tags, f'Wrong read group for {name}')
        if flag & 16:
            seq, qual = reverse(seq), qual[::-1]
        check((seq, qual) == (original, quality), f'BAM bases/qualities differ for {name} {role}')
        counts['primary_reads'] += 1
        if flag & 4:
            continue
        check(pos >= prev, 'BAM records not in coordinate order on test contig')
        prev = pos
        counts['mapped_reads'] += 1
        counts['proper_pair_reads'] += bool(flag & 2)
        mapped_roles[role] += 1
        if role != 'SE':
            pairs[name][role] = (chrom, pos, rnext, pnext, flag)
        if layout:
            left, right, flip = layout[name]
            rev = flip if role in ('R1', 'SE') else not flip
            span = sum(int(n) for n,op in re.findall(r'(\d+)([MIDNSHP=X])', cigar) if op in 'MDN=X')
            same = rev == bool(flag & 16)
            offset = abs((right - (pos + span - 1)) if rev else (left - pos))
        elif prior:
            ref = prior[name][role]
            same = ref['reverse'] == bool(flag & 16)
            offset = abs(pos - ref['pos'])
        else:
            continue
        positions['same_orientation'] += same
        positions['exact_position_and_strand'] += same and offset == 0
        positions['within_3_bp_and_strand'] += same and offset <= 3
    check(len(expected)==excluded, 'Unexpected number of selected FASTQ reads absent from BAM')
    for name, rec in pairs.items():
        if set(rec) == {'R1', 'R2'}:
            for a,b in ((rec['R1'],rec['R2']),(rec['R2'],rec['R1'])):
                check(a[2] in ('=', b[0]) and a[3] == b[1] and bool(a[4] & 32) == bool(b[4] & 16),
                      f'Wrong mate coordinates or orientation for {name}')
    check(counts['mapped_reads'] > 0, 'BAM has no mapped reads')
    if layout or prior:
        check(positions['within_3_bp_and_strand'] >= 0.95 * counts['mapped_reads'], 'Independent coordinates disagree')
    return dict(counts=counts, mapped_by_role=mapped_roles, coordinates=positions)


def verified_history(project, summary):
    from ngsme_history.writer import History
    state = History(project).read(verify=True)[0]
    last, = [e for e in state.events.values() if e['run_id']==summary['run_id'] and e['event_type']=='run.finished']
    check(last['event_type'] == 'run.finished' and last['payload']['status'] == summary['status'], 'History status')
    check(last['payload']['selected_artifact_ids'] == summary['selected_artifact_ids'], 'History selection')
    if summary['status'] == 'succeeded':
        step = {event['payload']['step_key']: event for event in state.steps.values()
                if event['run_id'] == summary['run_id']}
        chain=['reads.mapping_and_incremental_merge','qc.markduplicates']
        if state.finished[step['qc.bqsr.apply']['step_id']]['payload']['status']=='succeeded':
            chain.extend(['qc.bqsr.train','qc.bqsr.apply'])
        chain.extend(['qc.qualimap','variants.call','qc.multiqc','qc.interpret_alignment','results.publish'])
        for prev,nxt in zip(chain,chain[1:]):
            check(step[prev]['step_id'] in step[nxt]['payload']['depends_on_step_ids'], 'Missing history link: '+nxt)
        check(any(state.artifacts[a]['kind'] == 'variants.vcf' or
                  state.artifacts[a]['location'].get('path', '').endswith(('.vcf','.vcf.gz'))
                  for a in summary['selected_artifact_ids']), 'VCF not selected')
    return len(state.events)


def one_run(project, sam, bcftools, hashes, layout=None, prior=None):
    summary_path, = project.glob('runs/*/run_summary.json')
    summary = read(summary_path)
    check(summary['status'] == 'succeeded' and not summary['unfinished_step_ids'], str(summary_path))
    root = summary_path.parent
    bam, call_dir = Path(summary['bam']), Path(summary['calling_directory'])
    plan = read(root / 'genome-plan.json')
    sample = plan['sample_id']
    vcf = call_dir / 'results/variants.vcf'
    raw_bam = Path(summary['mapping_bam'])
    proof = read(raw_bam.parent / 'verification.json')
    manifest = read(bam.parent/'manifest.json')['files']
    output(sam, 'quickcheck', '-v', bam)
    check(sha(raw_bam) == proof['sha256'] and sha(str(raw_bam)+'.bai') == proof['index_sha256'], 'Mapping BAM/BAI SHA-256')
    check(sha(bam)==manifest['final.bam']['sha256'] and sha(str(bam)+'.bai')==manifest['final.bam.bai']['sha256'], 'Final BAM/BAI SHA-256')
    check(all(sha(project/'FastQ'/k) == v for k,v in hashes.items()), 'Source FASTQ modified')
    selects = {f.parent.name: read(f) for f in sorted(root.glob('qc/*/selected.json'))}
    header = output(sam, 'view', '-H', bam).splitlines()
    check(any('SO:coordinate' in s for s in header if s.startswith('@HD')), 'Header sort order')
    groups = [dict(f.split(':',1) for f in s.split('\t')[1:]) for s in header if s.startswith('@RG')]
    check(sorted(g['ID'] for g in groups) == sorted(selects) and all(g['SM'] == sample for g in groups), 'Read groups / SM')
    selected_reads=sum(v['read_count'] for v in selects.values())
    if proof.get('mapped_only'):
        check(proof['input_reads']==selected_reads and int(output(sam,'view','-c','-f','4',bam))==0,
              'Filtered BAM and mapping denominator')
    primary=proof['primary_mapped'] if proof.get('mapped_only') else selected_reads
    alignment = bam_reads(sam, raw_bam, selects, layout, prior, excluded=selected_reads-primary)
    check(alignment['counts']['primary_reads']==primary, 'Primary count')
    contig = next(s.split('\t')[1][3:] for s in header if s.startswith('@SQ'))
    check(int(output(sam,'view','-c','-F','2308',bam,contig)) == alignment['counts']['mapped_reads'], 'Indexed query')
    coverage = dict(zip(('contig','start','end','reads','covered_bases','percent','mean_depth','mean_baseq','mean_mapq'),
                        output(sam,'coverage',bam).splitlines()[-1].split('\t')))
    levels = [(p.parent.name, c) for p in root.glob('mapping/**/commands.json') for c in read(p)]
    check(all(not any(c['exit_codes']) for _,c in levels), 'A mapping/merge command failed')
    index, = [c['pipeline'][0] for _,c in levels if c['label'] == 'Mapper index']
    check(index[index.index('--base-change')+1] == 'C,T', 'HISAT-3N index conversion')
    maps = [(j,c) for j,c in levels if c['label'] == 'Mapping → read group → coordinate sort']
    check(len(maps) == len(selects), 'HISAT-3N count')
    for j,c in maps:
        mapper = c['pipeline'][0]
        check(mapper[mapper.index('--base-change')+1] == 'C,T' and '--no-spliced-alignment' in mapper, 'HISAT-3N DNA mode')
        check(('-U' in mapper) if 'SE' in selects[j]['roles'] else ('-1' in mapper and '-2' in mapper), 'Mate mode')
    merges = [(j,c) for j,c in levels if c['label'] == 'SAMtools merge']
    overlaps = [(m,j) for m,a in merges for j,b in maps
                if max(a['started_at'],b['started_at']) < min(a['finished_at'],b['finished_at'])]
    commands = read(call_dir/'commands.json')
    call, = [c for c in commands if c['label'] == 'freebayes']
    check(all(not any(c['exit_codes']) for c in commands) and call['pipeline'][0][-5:] == ['-p','2','-C','2','reads.bam'],
          'FreeBayes arguments / status')
    call_plan = read(call_dir/'plan.json')
    check(sha(call_plan['inputs']['bam'])==sha(bam) and call_plan['inputs']['reference'] == plan['inputs']['reference'], 'Caller inputs')
    check(call['started_at'] >= max(c['finished_at'] for _,c in maps+merges), 'Calling before finalized mapping')
    records = calls(bcftools, vcf, plan['inputs']['reference'])
    check(output(bcftools, 'query', '-l', vcf).splitlines() == [sample], 'VCF sample')
    native_report = read(call_dir/'report.json')['results']['variants.vcf']
    check(int(output(bcftools, 'view','-H',vcf).count('\n')) == native_report['records'], 'VCF record count')
    bams = list((root/'mapping').rglob('*.bam'))
    check((len(bams) == 1) if plan['save_space'] else len(bams) >= len(selects)+1, 'Intermediate BAM retention')
    return dict(project=str(project), summary_path=str(summary_path), bam=str(bam), vcf=str(vcf), alignment=alignment,
                coverage=coverage, bam_bytes=bam.stat().st_size, bam_sha256=manifest['final.bam']['sha256'], records=records,
                raw_sha256_preserved=True, mapping_bam_preserves_selected_bases_and_qualities=True,
                index_builds=1, mapping_jobs=len(maps), merges=len(merges), overlaps=overlaps,
                intermediate_bams=len(bams)-1, history_events=verified_history(project, summary))


def qc_evidence(project, work, se):
    root = next(project.glob('runs/*/run_summary.json')).parent
    snapshots = list((root/'inputs').glob('adapters.fasta'))
    check(len(snapshots) == 1 and sha(snapshots[0]) == sha(work/'shared inputs/confirmed adapters.fa'), 'Adapter snapshot')
    reports = []
    for job, lane in zip(sorted((root/'qc').iterdir()), ('adapter','quality','clean')):
        r = read(job/'resolution.json')
        selected = read(job/'selected.json')
        baseline = read(job/'baseline/analysis/analysis.json')
        candidates = baseline['extensions']['ngsme.legacy']['variant_plan']['variants']
        check(len(candidates) == 1 and candidates[0]['role'] == 'candidate', 'Expected a single QC candidate')
        selected_paths = selected['roles'].values()
        data = dict(lane=lane, decision=baseline['preprocessing_plan']['decision'], operations=r['operations'],
                    trimmed=selected['trimmed'], selected_records=selected['read_count'])
        native = list(job.glob('main/reports/**/*.json'))
        if lane == 'clean':
            check(r['status'] == 'skip' and not native and not selected['trimmed'], 'Clean controls unnecessarily trimmed')
            check(all(Path(f).parent == project/'FastQ' for f in selected_paths), 'Clean source differs')
        else:
            check(r['status'] == 'run' and selected['trimmed'] and len(native) == 1, 'Expected Cutadapt')
            tool = read(native[0])
            args, counts = tool['command_line_arguments'], tool['read_counts']
            data.update(cutadapt_version=tool['cutadapt_version'], input=counts['input'], output=counts['output'],
                        removed_too_short=counts['filtered']['too_short'], min_length=r['minimum_length'],
                        q_parameter=args[args.index('-q')+1], quality_trimmed_bases=tool['basepair_counts']['quality_trimmed'])
            check(counts['input'] == 2800 and counts['output']*(1 if se else 2) == selected['read_count'], 'Cutadapt counts')
            check(('-p' in args) == (not se), 'Cutadapt PE flag')
            if not se:
                check('--pair-filter=any' in args, 'Pair survival policy')
            if lane == 'adapter':
                snapshot = str(snapshots[0])
                check(args[args.index('-a')+1] == 'file:'+snapshot and
                      (se or args[args.index('-A')+1] == 'file:'+snapshot), 'Adapter FASTA passed to Cutadapt')
                check(counts['output'] == 2744 and counts['filtered']['too_short'] == 56, 'Failed to filter known short inserts')
                before = read(job/'baseline/dataset.json')['roles']
                before_sig = sum('AGATCGGAAGAGC' in s for f in before.values() for _,s,_ in fastq(f))
                after_sig = sum('AGATCGGAAGAGC' in s for f in selected_paths for _,s,_ in fastq(f))
                check(before_sig > 1000 and after_sig == 0, 'Known adapter suffix retained')
                data.update(adapter_signature_before=before_sig, adapter_signature_after=after_sig,
                            read1_with_adapter=counts['read1_with_adapter'], read2_with_adapter=counts['read2_with_adapter'])
            else:
                check('-a' not in args and '-A' not in args and data['q_parameter'] == '20', 'Quality-only command')
                check(counts['output'] == 2800 and all(len(s) == 72 for f in selected_paths for _,s,_ in fastq(f)),
                      'Quality trimming failed to recover the correct insert length')
            post = read(job/'main/post/analysis/analysis.json')
            data['post_decision'] = post['preprocessing_plan']['decision']
            check(post['extensions']['ngsme.legacy']['analysis_context']['all_core_data_available'], 'Incomplete post-trim QC')
        reports.append(data)
    check(len(reports) == (1 if se else 3), 'Wrong number of FASTQ jobs')
    return reports


def verify(root, work, sam, bcftools):
    sys.path.insert(0, str(root))
    cases = read(work/'cases.json')
    truth = read(work/'truth.json')
    layout = read(work/'layout.json')
    evidence = {}
    for key, path in cases.items():
        project = Path(path)
        job = read(project/'execution.json')
        hashes = read(project/'raw.sha256.json')
        check(all(sha(project/'FastQ'/k) == v for k,v in hashes.items()), 'Source FASTQ changed')
        check(not (project/'.ngsme.lock').exists(), 'Project still locked')
        if key in ('native','converted','se'):
            check(job['exit_code'] == 0, f'{key} failed: {project}/console.log')
            res = one_run(project, sam, bcftools, hashes, layout=layout)
            res['qc'] = qc_evidence(project, work, key == 'se')
            observed = {(c['pos'], c['ref'], c['alt']): c for c in res['records']}
            for pos, ref, alt, gt in truth['genetic']:
                check(observed.get((pos,ref,alt), {}).get('gt') == gt, f'Missed genetic truth {pos} {key}')
            technical = tuple(truth['technical_site'])
            check((technical in observed) == (key == 'converted'), 'Could not distinguish the conversion control')
            check(len(observed) == len(truth['genetic']) + (key == 'converted'), 'Unexpected synthetic-control variants')
            evidence[key] = dict(job, **res)
        else:
            check(job['exit_code'] != 0 and not list(project.glob('VariantCalling/*/results/*.vcf')), 'Unexpected VCF')
            summaries = list(project.glob('runs/*/run_summary.json'))
            if key == 'unknown_adapter':
                check(len(summaries) == 1 and read(summaries[0])['status'] == 'failed', 'Missing failed run')
                run = summaries[0].parent
                res = read(run/'qc/J0001/resolution.json')
                check(res['status'] == 'blocked' and not (run/'mapping').exists(), 'Unconfirmed adapter accepted')
                detail = res['reasons'][0]
                verified_history(project, read(summaries[0]))
            else:
                detail = (project/'console.log').read_text().splitlines()[0]
                check(('Неполная пара' if key == 'orphan' else 'base_change') in detail and not summaries,
                      'Did not reject wrong config before analysis')
            evidence[key] = dict(job, project=str(project), stopped_before_mapping=True, reason=detail)
    save(work/'verification.json', dict(truth=truth, cases=evidence))
    print('Verified native, converted, SE and three expected failures:', work/'verification.json')
