"""Single-sample small-variant calling profiles, plus Strelka's matched somatic mode."""
import csv
import io
from pathlib import Path


# key, prompt, default, conversion or allowed choices
THREADS = ('threads', 'Число потоков', '1', 'threads')
PLOIDY = ('ploidy', 'Плоидность', '2', 'positive')
FIELDS = {
    'freebayes': [PLOIDY, ('alt_count', 'Минимум прочтений с альтернативным аллелем', '2', 'nonnegative')],
    'nvc': [PLOIDY, ('support', 'Минимальная глубина поддержки аллеля', '0', 'nonnegative')],
    'speedseq': [THREADS, ('qual', 'Минимальный QUAL варианта', '1', 'number')],
    'deepvariant': [('model', 'Модель DeepVariant', 'WGS', ('WGS', 'WES', 'PACBIO', 'ONT_R104')), THREADS],
    'varscan': [('coverage', 'Минимальное покрытие', '8', 'positive'),
                ('frequency', 'Минимальная доля альтернативного аллеля', '0.01', 'fraction')],
    'bcftools': [('caller', 'Модель вызова', 'multiallelic', ('multiallelic', 'consensus')),
                 ('mapq', 'Минимальное качество картирования', '0', 'quality'),
                 ('baseq', 'Минимальное качество основания', '1', 'quality')],
    'vardict-java': [('frequency', 'Минимальная доля альтернативного аллеля', '0.01', 'fraction'), THREADS],
    'clair3': [('platform', 'Платформа секвенирования', 'ilmn', ('ilmn', 'ont', 'hifi')), THREADS,
               ('all_contigs', 'Анализировать также контиги с нестандартными именами', 'no', ('yes', 'no'))],
    'strelka': [('mode', 'Режим Strelka2', 'germline', ('germline', 'somatic')),
                ('exome', 'Экзом или целевая панель', 'no', ('yes', 'no')), THREADS],
    'platypus-variant': [THREADS, ('min_reads', 'Минимум поддерживающих прочтений', '2', 'positive')],
    'octopus': [PLOIDY, THREADS],
}


def command(conda, prefix, binary, *args):
    return [str(conda), 'run', '--no-capture-output', '--prefix', str(prefix),
            str(Path(prefix)/'bin'/binary), *map(str, args)]


def stage(label, *pipeline, stdout=None):
    return {'label': label, 'pipeline': list(pipeline), 'stdout': stdout}


def mount(source, target, readonly=True):
    buf = io.StringIO()
    csv.writer(buf, lineterminator='').writerow(['type=bind', 'src='+str(source), 'dst='+target,
                                                  *(['ro'] if readonly else [])])
    return ['--mount', buf.getvalue()]


def clair_workspace(plan):
    # Clair3's subprocesses split absolute paths on whitespace. The data stay on the project disk.
    return Path('/tmp')/('ngsme-clair3-'+Path(plan['directory']).name)


def caller_commands(plan):
    t, opts = plan['tool'], plan['options']
    p, sam, conda = plan['prefix'], plan['sam_prefix'], plan['conda']
    work = Path(plan['directory'])/'work'
    bed = 'targets' in plan['inputs']
    def cmd(binary, *args):
        return command(conda, p, binary, *args)
    def region(flag):
        return [flag, 'targets.bed'] if bed else []
    ref, bam, vcf = 'ref.fa', 'reads.bam', 'calls.vcf'
    products = {vcf: 'variants.vcf'}
    if t == 'freebayes':
        mq = ['--min-mapping-quality', opts['min_mapping_quality']] if 'min_mapping_quality' in opts else []
        steps = [stage(t, cmd(t, '-f', ref, '-p', opts['ploidy'], '-C', opts['alt_count'], *mq, *region('-t'), bam), stdout=vcf)]
    elif t == 'nvc':
        steps = [stage(t, cmd('naive_variant_caller.py', '-r', ref, '-b', bam, '-i', bam+'.bai', '-v',
                              '-p', opts['ploidy'], '-d', opts['support'], *region('--regions_filename'), '-o', vcf))]
    elif t == 'speedseq':
        # The upstream script builds its worker commands internally. Use only fixed relative names.
        steps = [stage(t, cmd(t, 'var', '-K', 'speedseq.config', '-t', opts['threads'], '-q', opts['qual'],
                              '-o', 'calls', *region('-w'), ref, bam))]
        products = {'calls.vcf.gz': 'variants.vcf.gz'}
    elif t == 'deepvariant':
        image = Path(p)/'share/ngsme/deepvariant-1.9.0.sif'
        container = not (Path(p)/'bin/run_deepvariant').is_file()
        base = '/inputs/' if container else str(work)+'/'
        out = '/work/' if container else str(work)+'/'
        args = ['--model_type', opts['model'], '--ref', base+ref, '--reads', base+bam,
                '--output_vcf', out+'calls.vcf.gz', '--num_shards', opts['threads'],
                '--intermediate_results_dir', out+'deepvariant-tmp']
        if bed: args += ['--regions', base+'targets.bed']
        if container:
            binds = mount(work, '/work', False)
            for name in [ref, ref+'.fai', bam, bam+'.bai'] + (['targets.bed'] if bed else []):
                binds += mount(work/name, '/inputs/'+name)
            argv = cmd('apptainer', 'exec', '--cleanenv', *binds, '--pwd', '/work', image,
                       '/opt/deepvariant/bin/run_deepvariant', *args)
        else:
            argv = cmd('run_deepvariant', *args)
        steps = [stage(t, argv)]
        products = {'calls.vcf.gz': 'variants.vcf.gz'}
    elif t == 'varscan':
        pile = command(conda, sam, 'samtools', 'mpileup', '-f', ref, *region('-l'), bam)
        call = cmd('varscan', 'mpileup2cns', '--min-coverage', opts['coverage'], '--min-var-freq',
                   opts['frequency'], '--variants', '1', '--output-vcf', '1', '--vcf-sample-list', 'sample.txt')
        steps = [stage('SAMtools mpileup | VarScan 2', pile, call, stdout=vcf)]
    elif t == 'bcftools':
        pile = cmd(t, 'mpileup', '-Ou', '-f', ref, '-q', opts['mapq'], '-Q', opts['baseq'], *region('-R'), bam)
        calling_model = '-m' if opts['caller'] == 'multiallelic' else '-c'
        steps = [stage('BCFtools mpileup | call', pile, cmd(t, 'call', calling_model, '-v', '-Oz', '-o', 'calls.vcf.gz'))]
        products = {'calls.vcf.gz': 'variants.vcf.gz'}
    elif t == 'vardict-java':
        freq, sample = opts['frequency'], plan['sample_id']
        steps = [stage('VarDict | strand bias | VCF',
                       cmd(t, '-G', ref, '-f', freq, '-N', sample, '-b', bam, '-th', opts['threads'],
                           '-z', '1', '-c', '1', '-S', '2', '-E', '3', '-g', '4', 'targets.bed'),
                       cmd('teststrandbias.R'), cmd('var2vcf_valid.pl', '-N', sample, '-f', freq), stdout=vcf)]
    elif t == 'clair3':
        alias = clair_workspace(plan)
        args = ['--bam_fn='+str(alias/bam), '--ref_fn='+str(alias/ref), '--threads='+opts['threads'],
                '--platform='+opts['platform'], '--model_path='+str(alias/'model'), '--output='+str(alias/'clair3'),
                '--sample_name='+plan['sample_id']]
        if bed: args += ['--bed_fn='+str(alias/'targets.bed')]
        if opts['all_contigs'] == 'yes': args += ['--include_all_ctgs']
        steps = [stage(t, cmd('run_clair3.sh', *args))]
        products = {'clair3/merge_output.vcf.gz': 'variants.vcf.gz'}
    elif t == 'strelka':
        germline = opts['mode'] == 'germline'
        entry = 'configureStrelkaGermlineWorkflow.py' if germline else 'configureStrelkaSomaticWorkflow.py'
        args = ['--bam', bam] if germline else ['--normalBam', bam, '--tumorBam', 'tumor.bam']
        if opts['exome'] == 'yes': args += ['--exome']
        if bed: args += ['--callRegions', 'targets.bed.gz']
        steps = [stage('Strelka2 configuration', cmd(entry, *args, '--referenceFasta', ref, '--runDir', 'strelka')),
                 stage('Strelka2 workflow', [conda, 'run', '--no-capture-output', '--prefix', p,
                       str(work/'strelka/runWorkflow.py'), '-m', 'local', '-j', opts['threads']])]
        names = ['variants.vcf.gz'] if germline else ['somatic.snvs.vcf.gz', 'somatic.indels.vcf.gz']
        products = {'strelka/results/variants/'+name: name for name in names}
    elif t == 'platypus-variant':
        steps = [stage(t, cmd('platypus', 'callVariants', '--refFile='+ref, '--bamFiles='+bam,
                              '--nCPU='+opts['threads'], '--minReads='+opts['min_reads'], '--output='+vcf,
                              *(['--regions=targets.bed'] if bed else [])))]
    elif t == 'octopus':
        steps = [stage(t, cmd(t, '-R', ref, '-I', bam, '--caller', 'individual', '--organism-ploidy',
                              opts['ploidy'], '--threads', opts['threads'], *region('--regions-file'), '-o', vcf))]
    else:
        raise ValueError('Неизвестная программа: '+t)
    return steps, products
