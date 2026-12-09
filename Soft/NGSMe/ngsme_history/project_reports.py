"""Generate project PDFs from a frozen history prefix and record their provenance."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
import time

from fastqc_analyzer import __build__
from . import bridge,cycle
from .io import atomic,digest,encoded,local_path
from .validation import require
from .writer import History,uid,now


def recorded(project,mode,style=None,run_id=None):
    project=Path(project).resolve()
    history=History(project)
    frozen=history.snapshot()
    context=local_path(project,'logs/.history-report-'+uid()+'.json')
    bridge.session(project,context,operation='pdf-report')
    documents=[]
    command_files=set()
    try:
        for kind in (('brief','full') if mode=='both' else (mode,)):
            cwd=Path(__file__).resolve().parents[1]
            argv=[sys.executable,'-m','ngsme_history.pdf_report','--project',str(project),'--mode',kind,
                  '--through',str(frozen['last_seq'])]
            if run_id: argv+=['--run-id',run_id]
            if style: argv+=['--style',str(Path(style).resolve())]
            ex=dict(tool_name='ngsme-report',tool_version=__build__,argv=argv,cwd={'type':'external','uri':cwd.as_uri()},
                    started_at=now(),finished_at=None,exit_code=None,log_artifact_ids=[],environment_artifact_id=None)
            _,work=cycle.start_step(context,'reports.pdf.'+kind,execution=ex)
            start=time.monotonic()
            log=work/'execution.log'
            with log.open('wb') as err,(work/'render.json').open('wb') as output:
                proc=subprocess.Popen(argv,cwd=cwd,stdout=output,stderr=err)
                peak=None
                try:
                    if sys.platform.startswith('linux'):
                        _,status,usage=os.wait4(proc.pid,0)
                        proc.returncode=os.waitstatus_to_exitcode(status)
                        peak=usage.ru_maxrss*1024
                    else: proc.wait()
                except BaseException:
                    proc.kill();proc.wait();raise
            elapsed=time.monotonic()-start
            ex.update(finished_at=now(),exit_code=proc.returncode)
            resource=dict(pid=proc.pid,elapsed_s=elapsed,wait4_peak_rss_bytes=peak,exit_code=proc.returncode)
            if proc.returncode:
                reason=log.read_text(encoding='utf8',errors='replace')[-2000:] or 'Ошибка формирования комплекта документов'
                cycle.finish_step(context,'failed',reason,[log],execution=ex,seconds=elapsed,
                                  error={'code':'PDF_FAILED','message':reason,'details':{}},extensions={'ngsme.resources':resource})
                raise RuntimeError(reason)
            metadata=json.loads((work/'render.json').read_bytes())
            report=Path(metadata['output'])
            word=Path(metadata['docx_output'])
            commands=Path(metadata['commands_output'])
            require(word==report.with_suffix('.docx') and digest(word)==metadata['docx_sha256'] and
                    commands.parent==report.parent and digest(commands)==metadata['commands_sha256'] and
                    metadata['snapshot']==frozen, 'Не удалось подтвердить комплект документов')
            new_commands=commands not in command_files
            metrics=report.with_suffix('.resources.json')
            atomic(metrics,encoded(dict(resource,argv=argv,cwd=str(cwd),mode=kind,source_snapshot=frozen),True))
            files=[report,word,metrics,log]+([commands] if new_commands else [])
            event=cycle.finish_step(context,'succeeded','PDF, DOCX и журнал команд сохранены и проверены',files,execution=ex,seconds=elapsed,
                extensions={'ngsme.resources':resource,'ngsme.pdf_source':{'run_ids':metadata['run_ids'],'snapshot':metadata['snapshot'],
                            'format_sha256':metadata['format_sha256'],'pages':metadata['pages'],'mode':kind,
                            'docx_file':word.relative_to(project).as_posix(),'docx_sha256':metadata['docx_sha256'],
                            'commands_file':commands.relative_to(project).as_posix(),
                            'commands_sha256':metadata['commands_sha256'],'command_count':metadata['command_count']}})
            c,_=bridge.context(context)
            published={p.relative_to(project).as_posix() for p in (report,word,commands)}
            for item in event['payload']['output_artifacts']:
                if item['location'].get('path') in published:
                    c.setdefault('selected_artifact_ids',[]).append(item['artifact_id'])
            command_files.add(commands)
            bridge.save(context,c)
            documents.append(report)
        c,_=bridge.context(context);c['run_status']='succeeded';bridge.save(context,c)
    except BaseException as exc:
        c,_=bridge.context(context)
        if c.get('cycle_active'):
            cancelled=isinstance(exc,KeyboardInterrupt)
            cycle.finish_step(context,'cancelled' if cancelled else 'failed',str(exc) or 'Создание отчёта прервано',
                              error=None if cancelled else dict(code='PDF_FAILED',message=str(exc),details={}))
            if cancelled:
                c,_=bridge.context(context);c['run_status']='cancelled';bridge.save(context,c)
        raise
    finally:
        bridge.close(context)
    for commands in sorted(command_files): print('Журнал команд:',commands)
    return documents


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--project',type=Path,required=True)
    p.add_argument('--mode',choices=('brief','full','both'),required=True)
    p.add_argument('--style',type=Path)
    p.add_argument('--run-id')
    a=p.parse_args()
    try:
        for path in recorded(a.project,a.mode,a.style,a.run_id):
            print('PDF:',path)
            print('DOCX:',path.with_suffix('.docx'))
        return 0
    except (OSError,ValueError,RuntimeError) as exc:
        print('Отчёт: '+str(exc),file=sys.stderr);return 3


if __name__=='__main__':sys.exit(main())
