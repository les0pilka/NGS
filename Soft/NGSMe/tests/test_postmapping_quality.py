import contextlib
import io
import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from fastqc_analyzer.cli import main as analyzer
from fastqc_analyzer.errors import ReportError
from fastqc_analyzer.quality import interpret, text_report
from ngsme_history import bridge, calling
from ngsme_history.cycle_results import multiqc_input_groups
from ngsme_history import resource_manager as rm
from ngsme_history.quality_cli import report_groups
from ngsme_history.quality_resources import resources
from ngsme_history.quality_run import QualityRun, multiqc_table
from ngsme_history.validation import HistoryError


class PostmappingQualityTests(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root=Path(tmp.name)

    def put(self, name, data):
        p=self.root/name
        p.parent.mkdir(parents=True,exist_ok=True)
        p.write_text(data,encoding='utf8')
        return p

    @unittest.skipUnless(os.name == 'posix', 'Qualimap runs on Linux')
    def test_only_qualimap_bamqc_runs_without_display(self):
        conda = self.put('bin/conda', '#!/bin/sh\n[ "$DISPLAY" = ":0" ] || exit 1\nshift 4\nexec "$@"\n')
        tool = self.put('bin/qualimap', '''#!/bin/sh
set -e
[ "$1" = bamqc ]
[ -z "${DISPLAY+x}" ]
[ -z "${_JAVA_OPTIONS+x}${JAVA_OPTS+x}${JDK_JAVA_OPTIONS+x}" ]
[ "$JAVA_TOOL_OPTIONS" = "-XX:ActiveProcessorCount=4" ]
[ "${10}" = "--java-mem-size=1996M" ]
mkdir qualimap
echo HTML > qualimap/qualimapReport.html
echo table > qualimap/genome_results.txt
''')
        conda.chmod(0o755)
        tool.chmod(0o755)
        context = self.root/'context.json'
        bridge.session(self.root, context, operation='quality')
        bam = self.put('reads.bam', 'fixture')
        self.put('reads.bam.bai', 'index')
        spec = dict(prefix=str(self.root), executable=str(tool))
        messages = []
        run = QualityRun(context, self.root/'qc', {'qualimap':spec, 'multiqc':spec}, conda, notify=messages.append)
        with patch.dict(os.environ, DISPLAY=':0', JAVA_OPTS='-Xmx99m', JAVA_TOOL_OPTIONS='-Xmx99m',
                        JDK_JAVA_OPTIONS='-Xmx99m', _JAVA_OPTIONS='-Xmx99m'), \
                patch.object(rm, 'memory_available_bytes', return_value=(3072*rm.MIB, {})), \
                patch.object(rm, 'cpu_limit', return_value=6):
            out = run.qualimap(bam)
            self.assertTrue((out/'qualimapReport.html').is_file())
            self.assertIn('Жёлтая зона', messages[0])
            self.assertEqual(os.environ['JAVA_OPTS'], '-Xmx99m')
            self.assertEqual(os.environ['DISPLAY'], ':0')
            self.assertNotIn('DISPLAY', run.command('qualimap', '--help'))
            self.assertNotIn('DISPLAY', run.command('multiqc', '--help'))

    def test_multiqc_uses_file_names_when_trimmed_report_names_collide(self):
        jobs = [{'id':f'J{i:04d}', 'roles':{'SE':str(self.root/'FastQ'/source)}}
                for i, source in enumerate(('one.fq.gz', 'two.fq.gz', 'lane A/one.fq.gz'), 1)]
        plan = {'project':str(self.root), 'jobs':jobs}
        inputs = {j['id']+'-trimmed':[Path(j['id'])/'trimmed_fastqc.zip'] for j in jobs}
        groups = multiqc_input_groups(inputs, plan)
        self.assertEqual(groups, {'one.fq.gz/FastQ-trimmed':inputs['J0001-trimmed'],
                                  'two.fq.gz/FastQ-trimmed':inputs['J0002-trimmed'],
                                  'lane A/FastQ-trimmed':inputs['J0003-trimmed']})
        reports = self.root/'Results'/'saved-run'/'reports'
        self.put('Results/saved-run/reports/Mapping/genome-plan.json', json.dumps(plan))
        for j in jobs:
            self.put(f"Results/saved-run/reports/Reads/{j['id']}/baseline/fastqc/sample_fastqc.zip", '')
        labels = report_groups(reports)
        self.assertEqual(len(labels), 3)
        self.assertTrue(all('J000' not in label for label in labels))
        self.assertEqual(len({p for rows in labels.values() for p in rows}), 3)

    def test_native_tables_and_scaling(self):
        qa=self.put('genome_results.txt','number of reads = 1,500\nnumber of mapped reads = 1,200 (80%)\nmean coverageData = 30.5X\nThere is a 91.2% of reference with a coverageData >= 1X\n')
        pic=self.put('dups','## METRICS CLASS\tpicard.sam.DuplicationMetrics\nLIBRARY\tREAD_PAIRS_EXAMINED\tPERCENT_DUPLICATION\nlib1\t100\t0.125\nlib2\t100\t0\n\n## HISTOGRAM\n')
        gatk=self.put('BQSR','#:GATKTable:RecalTable0:\nReadGroup EventType EmpiricalQuality EstimatedQReported Observations Errors\nlane1 M 28.0 30.0 45000 13.5\nlane1 I 41 45 35000 0\n\n')
        multi=self.put('multiqc_report_data/multiqc_general_stats.txt','Sample\tfastqc-total_sequences\nlane1\t0.0028\nlane2\t0\n')
        report=interpret([('qualimap',qa),('markduplicates',pic),('bqsr',gatk),('multiqc',multi)])
        a,b,c,d=report['sections']
        self.assertIn(30.5,[x['value'] for x in a['metrics']])
        self.assertTrue(any('80.00%' in x for x in a['notes']))
        self.assertEqual([x['value'] for x in b['metrics'] if x['unit']=='%'],[12.5,0])
        self.assertTrue(any('-2.00' in x for x in c['notes']))
        self.assertEqual(len(c['metrics']),4)
        self.assertEqual([x['value'] for x in d['metrics']],['0.0028','0'])
        self.assertEqual(multiqc_table(self.root),multi)

    def test_missing_native_quantities_are_not_zero(self):
        p=self.put('report','#:GATKTable:RecalTable0:\nReadGroup EventType EmpiricalQuality EstimatedQReported Observations Errors\n\n')
        self.assertEqual(interpret([('bqsr',p)])['sections'][0]['status'],'insufficient_data')
        with self.assertRaises(ReportError): interpret([('markduplicates',p)])
        with self.assertRaises(ReportError): interpret([('qualimap',self.put('bad','number of reads = 1\nnumber of mapped reads = 3\n'))])
        with self.assertRaises(ReportError): interpret([('multiqc',self.put('bad','{invalid}'))])

    def test_cli_new_mode_is_offline_and_protects_source(self):
        p=self.put('with space genome.txt','number of reads = 27\n')
        dest=self.root/'out.json'
        with contextlib.redirect_stdout(io.StringIO()) as stdout:
            self.assertEqual(analyzer(['quality','--qualimap',str(p),'--format','json','--output',str(dest)]),0)
            self.assertEqual(json.loads(stdout.getvalue()),json.loads(dest.read_text()))
        self.assertEqual(analyzer(['quality','--qualimap',str(p),'--output',str(p)]),2)
        self.assertEqual(p.read_text(),'number of reads = 27\n')

    def test_fastqc_archive_in_combined_summary_with_scope(self):
        from zipfile import ZipFile
        p=self.root/'lane_fastqc.zip'
        with ZipFile(p,'w') as z:
            z.writestr('lane_fastqc/fastqc_data.txt','##FastQC\t0.12.1\n>>Basic Statistics\tpass\n#Measure\tValue\nFilename\tlane.fastq\nTotal Sequences\t19\nSequence length\t80-100\n%GC\t42\n>>END_MODULE\n')
        gatk=self.put('BQSR','#:GATKTable:RecalTable0:\nReadGroup EventType EmpiricalQuality EstimatedQReported Observations Errors\nJ0001 M 28 30 45000 13.5\n\n')
        multi=self.put('multiqc_general_stats.txt','Sample\tfastqc-total_sequences\nJ0001-raw | lane\t0.0028\n')
        result=interpret([('fastqc',p),('bqsr',gatk),('multiqc',multi)],{p:'J0001-raw'})
        s=result['sections'][0]
        self.assertEqual((s['read_file'],s['scope']),('lane.fastq','J0001-raw'))
        self.assertEqual([m['value'] for m in s['metrics']],[19,42,80,100])
        text=text_report(result)
        self.assertNotIn('J0001',text)
        self.assertIn('до обработки · lane.fastq',text)
        self.assertIn('lane.fastq · Наблюдения замен',text)
        self.assertIn('lane.fastq · до обработки · fastqc-total_sequences',text)

    def test_undefined_duplication_fraction_and_empty_library(self):
        p=self.put('dup','LIBRARY\tREAD_PAIRS_EXAMINED\tPERCENT_DUPLICATION\nlibA\t0\t?\n')
        s=interpret([('markduplicates',p)])['sections'][0]
        self.assertEqual([(m['unit'],m['value']) for m in s['metrics']],[('пар',0)])
        self.assertIn('не определил',s['notes'][0])

    def test_known_sites_required_explicit_skip_and_mismatch(self):
        ref=self.put('ref.fa','>chr1\nACGT\n')
        self.put('ref.fa.fai','chr1\t4\t6\t4\t5\n')
        with self.assertRaisesRegex(HistoryError,'known_sites'): resources(self.root,self.root,{},ref,'samtools')
        self.assertEqual(resources(self.root,self.root,{'bqsr':'skip'},ref,'samtools'),[])
        bad=self.put('KnownSites/bad.vcf','##fileformat=VCFv4.2\n##contig=<ID=1,length=4>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n1\t2\t.\tC\tT\t.\tPASS\t.\n')
        with self.assertRaisesRegex(HistoryError,'несовместим'): resources(self.root,self.root,{},ref,'samtools')
        with self.assertRaises(HistoryError): resources(self.root,self.root,{'bqsr':'skip','known_sites':[str(bad)]},ref,'samtools')
        import gzip
        gz=self.root/'ordinary.vcf.gz'
        gz.write_bytes(gzip.compress(bad.read_bytes()))
        with self.assertRaisesRegex(HistoryError,'BGZF'): resources(self.root,self.root,{'known_sites':[str(gz)]},ref,'samtools')

    def test_bam_selection_prefers_published_links_and_includes_imports(self):
        import os
        a=self.put('Results/run/final.bam','final')
        b=self.put('BAM/импорт со знаком пробела.bam','input')
        c=self.put('FASTA/legacy.bam','legacy')
        d=self.root/'runs/run/mapping/combined/combined.bam';d.parent.mkdir(parents=True)
        os.link(a,d)
        self.put('VariantCalling/run/work/reads.bam','scratch')
        self.assertEqual(set(calling.bams(self.root)),{a,b,c})
