"""Regression: reject unsupported paired mapping before collecting other settings."""
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT=Path(__file__).resolve().parents[1]


@unittest.skipUnless(os.name=='posix','Bash menu checks require Linux')
class MappingMenuTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory(prefix='mapping menu ')
        self.addCleanup(self.tmp.cleanup)
        self.root=Path(self.tmp.name)
        self.read=self.root/'R1.fastq'; self.read.write_text('@one\nACGT\n+\nIIII\n')
        self.ref=self.root/'reference.fa'; self.ref.write_text('>one\nACGTACGT\n')
        self.cfg=self.root/'config.json'
        self.env=dict(os.environ,TERM='dumb',TEST_PYTHON=sys.executable,TEST_ROOT=str(self.root),
                      TEST_READ=str(self.read),TEST_CONFIG=str(self.cfg),NGSME_HOME=str(self.root/'software'))

    def bash(self,commands,answers=''):
        setup='source "$1"; analyzer_python() { "$TEST_PYTHON" "$@"; }; LOG_FILE="$TEST_ROOT/setup.log"; : > "$LOG_FILE"; '
        return subprocess.run(['bash','-c',setup+commands,'test',str(ROOT/'ngsme.sh')],input=answers,
                              text=True,cwd=ROOT,env=self.env,capture_output=True,timeout=20)

    def test_seqmap_selects_se_without_consuming_input(self):
        p=self.bash('mapping_choose_mode seqmap; rc=$?; printf "RC=%s MODE=%s\\n" "$rc" "$INPUT"; read -r next; printf "NEXT=%s\\n" "$next"','1\n')
        self.assertIn('автоматически выбран SE',p.stdout)
        self.assertIn('RC=0 MODE=se',p.stdout)
        self.assertIn('NEXT=1',p.stdout)

    def test_graphmap_selects_se_without_input(self):
        p=self.bash('mapping_choose_mode graphmap; rc=$?; printf "RC=%s MODE=%s\\n" "$rc" "$INPUT"')
        self.assertIn('автоматически выбран SE',p.stdout)
        self.assertIn('RC=0 MODE=se',p.stdout)

    def test_mapme_selects_pe_without_consuming_input(self):
        p=self.bash('mapping_choose_mode mapme; printf "MODE=%s\n" "$INPUT"; read -r next; printf "NEXT=%s\n" "$next"','1\n')
        self.assertIn('автоматически выбран PE',p.stdout)
        self.assertIn('MODE=pe',p.stdout)
        self.assertIn('NEXT=1',p.stdout)

    def test_can_cancel_read_selection_after_automatic_se(self):
        p=self.bash('mapping_choose_mode seqmap; FASTQ_FILES=("$TEST_READ"); mapping_choose_read SE; printf "RC=%s\\n" "$?"','0\n')
        self.assertIn('RC=1',p.stdout)

    def test_paired_mapper_accepts_pe(self):
        p=self.bash('mapping_choose_mode minimap2; printf "RC=%s MODE=%s\\n" "$?" "$INPUT"','wrong\nPE\n')
        self.assertIn('Введите se или pe',p.stdout)
        self.assertIn('RC=0 MODE=pe',p.stdout)

    def write_config(self,**changes):
        cfg=dict(tool='seqmap',mode='se',r1=str(self.read),reference=str(self.ref),
                 organism='Homo sapiens',assembly='control',sample_id='test')
        cfg.update(changes);self.cfg.write_text(json.dumps(cfg))

    def test_cli_preflight_error_is_visible_and_logged(self):
        self.write_config(mode='pe',r2=str(self.root/'R2.fastq'))
        p=self.bash('mapping_validate_config "$TEST_CONFIG"; printf "RC=%s MESSAGE=%s\\n" "$?" "$MESSAGE"')
        self.assertIn('только SE',p.stderr)
        self.assertIn('RC=2 MESSAGE=',p.stdout)
        self.assertIn('только SE',(self.root/'setup.log').read_text())
        self.assertEqual(list(self.root.glob('mapping-config-error-*')),[])

    def test_missing_reference_path_is_visible(self):
        self.write_config(reference=str(self.root/'prjects/missing.fna'))
        p=self.bash('mapping_validate_config "$TEST_CONFIG"; printf "RC=%s\\n" "$?"')
        self.assertIn('Файл отсутствует:',p.stderr)
        self.assertIn('prjects/missing.fna',p.stderr)
        self.assertIn('RC=2',p.stdout)

    def test_menu_emits_automatic_se_and_one_thread(self):
        commands='''
CURRENT_PROJECT="$TEST_ROOT"
collect_targets() { FASTQ_FILES=("$TEST_READ"); }
find_analyzer_python() { ANALYZER_PYTHON="$TEST_PYTHON"; return 0; }
mapping_run_interactive() { cp -- "$1" "$TEST_ROOT/captured.json"; }
mapping_menu
'''
        answers=['7','1','1',str(self.ref),'Homo sapiens','test assembly','test sample','dna','illumina','1','']
        p=self.bash(commands,'\n'.join(answers)+'\n')
        self.assertEqual(p.returncode,0,p.stderr)
        c=json.loads((self.root/'captured.json').read_text())
        self.assertEqual(c['mode'],'se');self.assertNotIn('r2',c)
        self.assertEqual(c['threads'],1)
        self.assertEqual(len(c['jobs']),1);self.assertEqual(c['jobs'][0]['r1'],str(self.read))
        self.assertEqual(c['sample_id'],'test sample');self.assertNotIn('sample_id',c['jobs'][0])
        self.assertEqual(c['jobs'][0]['label'],'R1')
        self.assertIn('Общий идентификатор биологического образца',p.stdout)
        self.assertIn('автоматически выбран SE',p.stdout)
        self.assertNotIn('Число потоков',p.stdout)

    def test_reference_catalog_preserves_spaces_and_includes_legacy(self):
        (self.root/'FASTA/sub dir').mkdir(parents=True)
        (self.root/'Fasta').mkdir()
        primary=self.root/'FASTA/sub dir/human genome.fna.gz'; primary.touch()
        legacy=self.root/'Fasta/old.fa'; legacy.touch()
        (self.root/'FASTA/notes.txt').touch()
        p=self.bash('CURRENT_PROJECT="$TEST_ROOT"; mapping_choose_reference; printf "REF=%s\\n" "$INPUT"','2\n')
        self.assertIn('REF='+str(legacy),p.stdout)
        self.assertIn('human genome.fna.gz',p.stdout)
        self.assertNotIn('notes.txt',p.stdout)

    def test_tenth_mapper_selects_full_mapme_profile(self):
        for role in ('R1','R2'):
            (self.root/f'sample_{role}.fq').write_text('@same\nACGT\n+\nIIII\n')
        commands='''
CURRENT_PROJECT="$TEST_ROOT"
collect_targets() { FASTQ_FILES=("$TEST_ROOT/sample_R1.fq" "$TEST_ROOT/sample_R2.fq"); }
find_analyzer_python() { ANALYZER_PYTHON="$TEST_PYTHON"; return 0; }
mapping_run_interactive() { cp -- "$1" "$TEST_ROOT/captured.json"; }
mapping_menu
'''
        answers=['10','a','1',str(self.ref),'Homo sapiens','test assembly','HG001','1','']
        p=self.bash(commands,'\n'.join(answers)+'\n')
        self.assertEqual(p.returncode,0,p.stderr)
        c=json.loads((self.root/'captured.json').read_text())
        self.assertEqual((c['tool'],c['mode'],c['library'],c['platform']),('mapme','pe','dna','illumina'))
        self.assertEqual(c['parallel_jobs'],1)
        self.assertIn('MapMe 0.2.10',p.stdout)
        self.assertIn('CPU, калиброванный MAPQ для каждого конца пары',p.stdout)

    def test_reference_catalog_manual_override(self):
        (self.root/'FASTA').mkdir(); (self.root/'FASTA/test.fa').touch()
        p=self.bash('CURRENT_PROJECT="$TEST_ROOT"; mapping_choose_reference; printf "REF=%s\\n" "$INPUT"','m\n'+str(self.ref)+'\n')
        self.assertIn('REF='+str(self.ref),p.stdout)

    def test_menu_detects_metadata_without_organism_or_assembly_questions(self):
        (self.root/'FASTA').mkdir()
        ref=self.root/'FASTA/human genome.fna'
        ref.write_text('>NC_000001.11 Homo sapiens chromosome 1, GRCh38.p14 Primary Assembly\nACGT\n')
        commands='''
CURRENT_PROJECT="$TEST_ROOT"
collect_targets() { FASTQ_FILES=("$TEST_READ"); }
find_analyzer_python() { ANALYZER_PYTHON="$TEST_PYTHON"; return 0; }
mapping_run_interactive() { cp -- "$1" "$TEST_ROOT/captured.json"; }
mapping_menu
'''
        p=self.bash(commands,'7\n1\n1\n1\nsample\ndna\nillumina\n1\n\n')
        self.assertEqual(p.returncode,0,p.stderr)
        c=json.loads((self.root/'captured.json').read_text())
        self.assertEqual(c['organism'],'Homo sapiens')
        self.assertEqual(c['assembly'],'GRCh38.p14')
        self.assertEqual(c['reference'],str(ref))
        self.assertNotIn('Введите название',p.stdout)

    def test_reference_catalog_pages(self):
        (self.root/'FASTA').mkdir()
        for i in range(12): (self.root/f'FASTA/{i:02}.fa').touch()
        p=self.bash('CURRENT_PROJECT="$TEST_ROOT"; mapping_choose_reference; printf "REF=%s\\n" "$INPUT"','>\n12\n')
        self.assertIn('REF='+str(self.root/'FASTA/11.fa'),p.stdout)

    def test_batch_se_all_and_manual_pairs(self):
        other=self.root/'R2.fastq';other.write_text('@one/2\nACGT\n+\nIIII\n')
        commands='FASTQ_FILES=("$TEST_READ" "$TEST_ROOT/R2.fastq"); mapping_choose_jobs se "$TEST_ROOT/catalog.json" "$TEST_ROOT/jobs.json"'
        p=self.bash(commands,'a\n1\n');self.assertEqual(p.returncode,0,p.stderr)
        self.assertEqual(len(json.loads((self.root/'jobs.json').read_text())['jobs']),2)
        p=self.bash(commands.replace('jobs se','jobs pe'),'m\n1:2\n1\n');self.assertEqual(p.returncode,0,p.stderr)
        job=json.loads((self.root/'jobs.json').read_text())['jobs'][0]
        self.assertEqual(job['r1'],str(self.read));self.assertEqual(job['r2'],str(other))


if __name__=='__main__': unittest.main()
