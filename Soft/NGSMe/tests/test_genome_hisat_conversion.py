import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import Mock, patch

from ngsme_history import calling, genome_cycle, genome_plan, mapping
from ngsme_history.validation import HistoryError


class HisatConversionTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.project = Path(temp.name)
        reads = self.project / 'FastQ'
        reads.mkdir()
        for mate in (1, 2):
            (reads / f'lane_R{mate}.fastq').write_text('@pair\nACGT\n+\nIIII\n')
        fasta = self.project / 'FASTA'
        fasta.mkdir()
        self.reference = fasta / 'control.fa'
        self.reference.write_text('>chr1\nACGTACGT\n')
        self.config = self.project / 'settings.json'
        self.prefix = self.project / 'пакет HISAT-3N'
        self.ordinary = self.project / 'обычный HISAT2'
        self.tools = {}
        for command, prefix in [('hisat-3n', self.prefix), ('hisat2', self.ordinary),
                                ('samtools', self.project / 'samtools')]:
            self.tools[command] = dict(command=command, prefix=str(prefix),
                                       executable=str(prefix / 'bin' / command), version='fixture')
        self.conda = self.project / 'conda'

    def plan(self, options=None, mapper='hisat-3n'):
        config = dict(schema_version='2.0.0', mapper=mapper, trimmer='cutadapt', caller='freebayes',
                      sample_id='CONTROL', reference=str(self.reference), bqsr='skip')
        if options is not None:
            config['mapping_options'] = options
        self.config.write_text(json.dumps(config))
        with patch.object(genome_plan, 'cpu_limit', return_value=4), \
                patch.object(genome_plan.seqmap, 'memory_available_bytes', return_value=(8192 * 2**20, 'fixture')):
            return genome_plan.prepare(self.config, self.project, self.tools, self.conda)

    def check_commands(self, plan, effective, prefix, change=None):
        self.assertEqual(plan['mapper'], effective)
        settings = dict(plan['profile'], mode=plan['jobs'][0]['mode'])
        commands = {s['label']: s['argv'] for s in mapping.commands(settings, self.project, plan['tools'])}
        for label, suffix in [('index', '-build'), ('map', '')]:
            argv = commands[label]
            self.assertEqual(argv[0], str(prefix / 'bin' / (effective + suffix)))
            if change is None:
                self.assertNotIn('--base-change', argv)
            else:
                self.assertEqual(argv.count('--base-change'), 1)
                self.assertEqual(argv[argv.index('--base-change') + 1], change)
        self.assertIn('--no-spliced-alignment', commands['map'])
        self.assertIn('-1', commands['map'])
        self.assertIn('-2', commands['map'])

    def test_four_base_modes_and_unspecified_protocol(self):
        del self.tools['hisat-3n']
        for options, status in [({'conversion_status': 'none'}, 'none'),
                                ({'conversion_status': 'unknown'}, 'unknown'),
                                ({'base_change': ''}, 'unknown'),
                                ({'base_change': None}, 'unknown'), (None, 'unknown')]:
            with self.subTest(options=options):
                plan = self.plan(options)
                self.assertEqual(plan['requested_mapper'], 'hisat-3n')
                self.assertEqual(plan['conversion_status'], status)
                self.assertNotIn('base_change', plan['profile']['options'])
                self.check_commands(plan, 'hisat2', self.ordinary)

    def test_confirmed_and_legacy_explicit_base_change(self):
        del self.tools['hisat2']
        for options, status in [({'conversion_status': 'confirmed', 'base_change': 'T,C'}, 'confirmed'),
                                ({'base_change': 'A,G'}, 'specified')]:
            with self.subTest(status=status):
                plan = self.plan(options)
                self.assertEqual(plan['requested_mapper'], 'hisat-3n')
                self.assertEqual(plan['conversion_status'], status)
                self.check_commands(plan, 'hisat-3n', self.prefix, options['base_change'])

    def test_contradictory_and_invalid_configurations(self):
        for options in [{'conversion_status': 'none', 'base_change': 'C,T'},
                        {'conversion_status': 'unknown', 'base_change': 'C,T'},
                        {'conversion_status': 'confirmed'},
                        {'conversion_status': 'confirmed', 'base_change': 'G,G'},
                        {'conversion_status': 'typo'}]:
            with self.subTest(options=options), self.assertRaises(HistoryError):
                self.plan(options)

    def test_missing_ordinary_mapper(self):
        del self.tools['hisat2']
        with self.assertRaisesRegex(HistoryError, 'HISAT2'):
            self.plan({'conversion_status': 'none'})

    def test_hisat2_selected_directly(self):
        self.check_commands(self.plan(mapper='hisat2'), 'hisat2', self.ordinary)

    def test_mapper_name_for_bash_preflight(self):
        cli = [sys.executable, '-m', 'ngsme_history.genome_cycle', 'effective-mapper', '--config', self.config]
        for mapper, options, expected in [
                ('hisat-3n', {'conversion_status': 'unknown'}, 'hisat2'),
                ('hisat-3n', {'base_change': 'G,A'}, 'hisat-3n'),
                ('hisat-3n', {'conversion_status': 'confirmed'}, None),
                ('minimap2', {}, 'minimap2')]:
            with self.subTest(mapper=mapper, options=options):
                self.config.write_text(json.dumps(dict(mapper=mapper, mapping_options=options)))
                proc = subprocess.run(cli, cwd=Path(__file__).resolve().parents[1], capture_output=True,
                                      text=True, check=False, timeout=30)
                if expected is None:
                    self.assertNotEqual(proc.returncode, 0)
                    self.assertEqual(proc.stdout, '')
                    self.assertIn('base_change', proc.stderr)
                else:
                    self.assertEqual(proc.returncode, 0, proc.stderr)
                    self.assertEqual(proc.stdout, expected + '\n')

    def test_wizard_choices(self):
        for index, status in [('1', 'confirmed'), ('2', 'none'), ('3', 'unknown'), ('q', 'cancel')]:
            with self.subTest(status=status):
                statuses, changes = [], []

                def read(prompt, default, choices, notice):
                    if 'cutadapt' in choices: return 'cutadapt'
                    if 'hisat-3n' in choices: return 'hisat-3n'
                    if 'freebayes' in choices: return 'freebayes'
                    if 'skip' in choices: return 'skip'
                    if 'конверсии оснований' in prompt:
                        statuses.append(list(choices))
                        self.assertFalse(default)
                        return index
                    if 'C,T' in choices:
                        changes.append(list(choices))
                        return '4'
                    return str(default or ('1' if choices else ''))

                window = Mock()
                window.read.side_effect = read
                dest = self.project / f'wizard-{status}.json'
                if status == 'cancel':
                    with self.assertRaises(calling.Cancelled):
                        genome_cycle.wizard(self.project, self.project, dest, window)
                    self.assertFalse(dest.exists())
                else:
                    genome_cycle.wizard(self.project, self.project, dest, window)
                    options = json.loads(dest.read_text(encoding='utf-8'))['mapping_options']
                    self.assertEqual(options['conversion_status'], status)
                    self.assertEqual(options.get('base_change'), 'G,A' if status == 'confirmed' else None)
                self.assertEqual(len(statuses), 1)
                self.assertEqual(len(changes), int(status == 'confirmed'))
