import unittest

from ngsme_history.course_data import conclusions, retention, stages


def step(seq,key='qc.fastqc',sample='S1',branch='main',**values):
    return dict(dict(id=str(seq),seq=seq,key=key,sample=sample,branch_id=branch,branch=branch,
                     status='succeeded',start='2026-01-01T00:00:00Z',end='2026-01-01T00:00:05Z'),**values)


class CourseStageTest(unittest.TestCase):
    def test_mapping_rate_uses_input_reads_and_primary_alignments(self):
        run=dict(steps=[step(1,'reads.mapping_and_incremental_merge')],
                 mapping=[dict(mapped_only=True,records=11,primary_mapped=9,input_reads=12)])
        result=stages(run)[0]['result']
        self.assertIn('Из 12 прочтений картировано 9 (75 %)',result)
        self.assertIn('Без первичного выравнивания — 3',result)
        self.assertIn('картированных записей — 11',result)
        self.assertNotIn('100 %',result)

    def test_active_time_of_parallel_jobs_and_sampled_peak(self):
        steps=[step(1),step(2,'qc.interpret'),step(3,'processing.decision')]
        mon={'1':dict(t=0,end_ns=3*10**9,peak_rss_bytes=125),
             '2':dict(t=10**9,end_ns=5*10**9,peak_rss_bytes=173),
             '3':dict(t=11*10**9,end_ns=12*10**9,max_command_wait4_bytes=129)}
        g,=stages(dict(steps=steps,monitoring={'steps':mon}))
        self.assertEqual(g['duration_s'],6)
        self.assertEqual(g['duration_basis'],'monitor')
        self.assertEqual(g['peak_rss_bytes'],173)
        self.assertEqual(g['command_peak_bytes'],129)
        self.assertEqual(g['step_ids'],['1','2','3'])

    def test_educational_branches_samples_and_unknown_steps_remain_separate(self):
        rows=[step(1),step(2,'qc.fastqc.after'),step(3,sample='S2'),
              step(4,branch='experimental'),step(5,'future.step'),step(6,status='skipped')]
        result=stages(dict(steps=rows))
        self.assertEqual([g['key'] for g in result],['raw_qc','post_qc','raw_qc','raw_qc','future.step'])
        self.assertEqual(result[0]['step_ids'],['1','6'])
        self.assertEqual(result[0]['duration_s'],5)
        self.assertEqual(result[0]['duration_basis'],'history')
        self.assertIsNone(result[0]['peak_rss_bytes'])

    def test_partial_timing_and_single_command_peak_are_explicit(self):
        groups=stages(dict(steps=[step(1,'qc.bqsr.train'),step(2,'qc.bqsr.apply',status='failed',end=None)],
                           monitoring={'steps':{'1':dict(t=0,end_ns=10**9,max_command_wait4_bytes=512)}}))
        g,=groups
        self.assertEqual(g['duration_basis'],'partial')
        self.assertEqual(g['command_peak_bytes'],512)
        self.assertIsNone(g['peak_rss_bytes'])
        self.assertEqual(g['status'],'failed')
        self.assertIn('ошибка',g['result'])

    def test_skipped_stage_resources_are_missing_and_qualified(self):
        rows=[step(1,'qc.bqsr.train',status='skipped'),step(2,'qc.bqsr.apply',status='skipped')]
        g,=stages(dict(steps=rows,plan={'known_sites':[]}))
        self.assertIsNone(g['duration_s'])
        self.assertIsNone(g['peak_rss_bytes'])
        self.assertIn('Этап пропущен',g['result'])

    def test_strelka_output_units_and_indel_limit(self):
        results={'variants.vcf.gz':{'records':0},'genome.S1.vcf.gz':{'records':57}}
        r=dict(status='succeeded',steps=[step(1,'reads.mapping_and_incremental_merge'),step(2,'variants.call')],
               mapping=[dict(records=200,mapped=175,mapped_ge20=0)],
               plan=dict(mapper='seqmap',caller='strelka',profile=dict(mapq_model='validated.json',options={'indels':0}),
                         calling_options={'mode':'germline'},inputs={'targets':'targets.bed'}),
               calling=[{'results':results}])
        mapping,calling=stages(r)
        self.assertIn('R1 и R2',mapping['aim'])
        self.assertIn('MAPQ ≥ 20 — 0',mapping['result'])
        self.assertIn('BED',calling['aim'])
        self.assertIn('variants.vcf.gz — 0',calling['result'])
        self.assertIn('gVCF включает блоки',calling['result'])
        self.assertIn('допускались только замены',' '.join(conclusions(r)))

    def test_retention_counts_complete_matching_lanes_only(self):
        def counts(lane,phase,n):
            return dict(lane=lane,branch='main',phase=phase,data={'pairs':n})
        run=dict(plan={'jobs':[{'id':'A','mode':'pe'},{'id':'B','mode':'pe'}]},
                 counts=[counts('A','До обработки',5),counts('B','До обработки',200),counts('A','После обработки',2)],
                 resolutions=[{'lane':'A','data':{'status':'run'}},{'lane':'B','data':{'status':'skip'}}])
        self.assertEqual(retention(run)[1],[('Исходные',205),('После подготовки',202)])
        run['counts'].pop()
        self.assertIsNone(retention(run))

    def test_rounded_sparse_coverage_is_not_interpreted_as_no_mapped_bases(self):
        metric={'label':'Референс с глубиной ≥ 1×','value':0.0,'unit':'%'}
        r=dict(status='succeeded',alignment_quality=[{'tool':'qualimap','metrics':[metric]}])
        self.assertNotIn('100 %',' '.join(conclusions(r)))
        self.assertIn('указана как 0 %',' '.join(conclusions(r)))
        metric['value']=0.00004
        self.assertIn('0,00004 %',' '.join(conclusions(r)))

