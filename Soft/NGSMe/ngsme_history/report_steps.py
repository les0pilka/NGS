"""Group journal occurrences by operation, sample, branch, processing phase and outcome."""
from collections import OrderedDict
from datetime import datetime
from pathlib import Path
import shlex

from .monitor_summary import times

WHY={
 'processing.decision':'Выбрать дальнейшую обработку с учётом обнаруженных признаков и политики проекта.',
 'reads.validate_count':'Проверить структуру FASTQ и число прочтений для сравнения до и после обработки.',
 'qc.fastqc':'Измерить качество оснований, длины и адаптерный сигнал в выбранных прочтениях.',
 'qc.interpret':'Оценить количественные показатели FastQC по правилам анализатора.',
 'reads.trim':'Применить выбранную обработку к прочтениям по решению анализа качества.',
 'qc.compare':'Сопоставить качество и количество прочтений до и после обработки.',
 'reads.mapping_and_incremental_merge':'Определить координаты прочтений на одном референсе и собрать проверенный BAM образца.',
 'reads.mapping':'Определить референсные координаты прочтений.',
 'qc.markduplicates':'Пометить вероятные дубликаты по библиотекам перед коллингом.',
 'qc.bqsr.train':'Оценить ошибки качеств оснований по группам прочтений с маскированием известных вариантов.',
 'qc.bqsr.apply':'Применить рассчитанную модель к качествам оснований в BAM.',
 'qc.qualimap':'Проверить покрытие и свойства картирования BAM, выбранного для коллера.',
 'variants.call':'Определить варианты по выравниваниям относительно выбранного референса.',
 'qc.multiqc':'Сопоставить исходные отчёты программ в одной сводке запуска.',
 'qc.interpret_alignment':'Объединить измерения качества прочтений и выравниваний по нативным отчётам.',
 'results.publish':'Собрать проверенные BAM, VCF и отчёты в каталоге запуска.',
 'quality.publish':'Сохранить результаты выбранной процедуры оценки качества.',
 'sra.download':'Получить указанный набор прочтений из архива SRA.',
 'sra.convert':'Преобразовать архив прочтений в FASTQ.',
 'reads.publish':'Проверить и сохранить подготовленные файлы прочтений.',
 'route.stop':'Зафиксировать причину остановки и состояние незавершённых операций.',
 'qc.prepare':'Проверить входные файлы и настройки оценки качества.',
 'reports.pdf.brief':'Подготовить краткий документ из зафиксированного снимка истории.',
 'reports.pdf.full':'Подготовить подробный документ из зафиксированного снимка истории.'}
MAP_NAMES={'mapping.index':'Индекс референса','mapping.align':'Картирование файлов',
           'mapping.merge':'Объединение BAM с проверками','mapping.publish':'Проверка и публикация общего BAM'}
WANTED={'qc.markduplicates':'Picard MarkDuplicates','qc.bqsr.train':'BaseRecalibrator','qc.bqsr.apply':'ApplyBQSR',
        'qc.qualimap':'Qualimap BAM QC','qc.multiqc':'MultiQC','mapping.index':'Mapper index',
        'mapping.align':'Mapping → read group → coordinate sort','mapping.merge':'SAMtools merge'}


def step_groups(run):
    mon=run['monitoring'] or {}
    groups=OrderedDict()
    ordered=list(run['steps'])
    for choice in run['decisions']:
        ordered.append(dict(id=choice['id'],key='processing.decision',status='recorded',seq=choice['seq'],
                            start=choice['at'],end=None,reason=choice['reason'],sample=choice.get('sample'),lane='',phase='',outputs=[],
                            analysis_summary=None,execution=None,branch=choice['branch'],branch_id=choice['branch_id']))
    for step in sorted(ordered,key=lambda s:s['seq']):
        observed=mon.get('steps',{}).get(step['id'],{}) or mon.get('decisions',{}).get(step['id'],{})
        key=step['key'].removesuffix('.after')
        lane=observed.get('lane') or step['lane']
        phase=observed.get('phase') or {'До обработки':'raw','После обработки':'post'}.get(step['phase'],'')
        if step['key'].endswith('.after'): phase='post'
        if key not in ('qc.fastqc','qc.interpret','reads.validate_count'): phase=''
        ident=(step['sample'],step['branch_id'],key,phase,step['status'])
        g=groups.setdefault(ident,dict(key=key,phase=phase,branch=step['branch'],sample=step['sample'],
                                      status=step['status'],steps=[],lanes=[],resources={}))
        g['steps'].append(step)
        if lane and lane not in g['lanes']: g['lanes'].append(lane)
    for g in groups.values():
        data=[mon.get('steps',{}).get(s['id'],{}) or mon.get('decisions',{}).get(s['id'],{}) for s in g['steps']]
        iv=[(d.get('start_ns',d['t']),d['end_ns']) for d in data if 'end_ns' in d]
        if g['key']=='processing.decision': iv=list(set(iv))
        if not iv:
            def stamp(s): return int(datetime.fromisoformat(s.replace('Z','+00:00')).timestamp()*1e9)
            iv=[(stamp(s['start']),stamp(s['end'])) for s in g['steps'] if s['end']]
        metrics=times(iv)
        for key in ('peak_rss_bytes','peak_pss_bytes','max_command_wait4_bytes'):
            measured=[d[key] for d in data if d.get(key) is not None]
            metrics[key]=max(measured,default=None)
        g['resources']=metrics
    return list(groups.values())


def priority(cmd,key,caller):
    label=cmd.get('label','')
    pipe=cmd.get('pipeline',[])
    args=pipe[0] if pipe else []
    if label==WANTED.get(key) or key=='variants.call' and label.lower()==caller.lower(): return 0
    if key=='mapping.align' and 'SeqMap' in label: return 0
    if cmd.get('source')=='tool': return 0
    for mod,action in [('qc.interpret','analyze'),('reads.validate_count','count'),('qc.compare','compare')]:
        if key==mod and action in args and ('fastqc_analyzer' in args or 'ngsme_history.cycle' in args): return 0
    return 1 if cmd.get('source','runner')=='runner' else 5


def command_examples(run,g,substage=None):
    key=substage or g['key']
    ids={s['id'] for s in g['steps']}
    caller=(run.get('plan') or {}).get('caller','')
    records=[c for c in run['commands'] if c.get('step_id') in ids and (not substage or c.get('stage')==substage)]
    ranked=sorted((c for c in records if c.get('pipeline')),key=lambda c:priority(c,key,caller))
    chosen=[c for c in ranked if priority(c,key,caller)<5]
    if not chosen and not substage:
        for s in g['steps']: chosen.extend(run['historical_commands'].get(s['id'],[]))
        chosen.sort(key=lambda c:priority(c,key,caller))
    if not chosen and not substage:
        for s in g['steps']:
            if s['status'] in ('skipped','blocked'): continue
            mon=run['monitoring'] or {}
            measured=mon.get('steps',{}).get(s['id'],{}) or mon.get('decisions',{}).get(s['id'],{})
            ex=s['execution'] or {}
            # Internal operations share their real Python driver. Preserve that distinction.
            if measured.get('driver'):
                chosen.append(dict(pipeline=[measured['driver']],cwd=measured['cwd'],label='Вызов управляющей программы',driver=True))
            elif ex.get('argv') and ex['argv']!=['fastqc-analyzer','qc.interpret_alignment']:
                cwd=(ex.get('cwd') or {}).get('path')
                chosen.append(dict(pipeline=[ex['argv']],cwd=cwd,label='Команда из истории'))
    examples=[];seen=set()
    for c in chosen:
        signature=c.get('label') or tuple(p[0] for p in c['pipeline'])
        if signature not in seen:
            seen.add(signature);examples.append(c)
    return examples


def aliases(project,run):
    values={'P':str(project),'R':str(project/'runs'/run['id'])}
    plan=run['plan'] or {}
    prefixes=[Path(tool['prefix']).parent for tool in plan.get('tools',{}).values() if tool.get('prefix')]
    if prefixes and all(p==prefixes[0] for p in prefixes): values['E']=str(prefixes[0])
    if plan.get('conda'): values['C']=str(plan['conda'])
    for c in run['commands']:
        argv=c['pipeline'][0] if c.get('pipeline') else []
        if c.get('source')=='python' and argv:
            values.setdefault('PY',argv[0])
            if '--context' in argv and argv.index('--context')+1<len(argv):
                values.setdefault('CTX',argv[argv.index('--context')+1])
        log=c.get('stderr')
        if log and Path(log).parent==project/'logs' and Path(log).name.startswith('full-cycle-'):
            values.setdefault('LOG',log)
    return values


def shellarg(value,variables):
    value=str(value)
    for sym,base in sorted(variables.items(),key=lambda item:-len(item[1])):
        if value==base: return '"$'+sym+'"'
        if value.startswith(base+'/'): return '"$'+sym+'"/'+shlex.quote(value[len(base)+1:])
    return shlex.quote(value)


def shell_command(cmd,variables):
    q=lambda x:shellarg(x,variables)
    cwd=cmd.get('cwd')
    if cwd and not Path(cwd).is_absolute(): cwd=str(Path(variables['P'])/cwd)
    pipes=[' '.join(q(a) for a in argv) for argv in cmd['pipeline']]
    dst,log=cmd.get('stdout'),cmd.get('stderr')
    if log and len(pipes)>1:
        pipes[:-1]=[line+' 2>> '+q(log) for line in pipes[:-1]]
    line=' | '.join(pipes)
    if dst:
        mode=' >> ' if cmd.get('stdout_append') or cmd.get('source')=='runner' and dst==log else ' > '
        line+=mode+q(dst)
    if log: line+=' 2>&1' if dst==log else (' 2>> ' if cmd.get('stderr_append',True) else ' 2> ')+q(log)
    return ('cd -- '+q(cwd)+' &&\n' if cwd else '')+line
