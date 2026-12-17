"""Collect one Linux run and register the resulting immutable measurements in its history."""
import argparse
from pathlib import Path
import shutil
import tempfile

from . import bridge, resource_manager
from .io import atomic, encoded
from .monitor_sample import collect
from .monitor_summary import summarize
from .quality_run import link_or_copy
from .validation import require
from .writer import artifact


def finish(context,folder):
    c,h=bridge.context(context)
    rid=c['run_id']
    run=h.root/'runs'/rid
    require(folder.resolve()==run/'monitoring','Каталог мониторинга принадлежит другому запуску')
    summary=summarize(folder,h.root)
    require(summary['run_id']==rid and not summary['owner_lost'],'Монитор потерял основной процесс')
    files=['summary.json','commands.json','processes.jsonl','files.jsonl','samples.jsonl','disk.jsonl','events.jsonl']
    measured = resource_manager.observation(run/'mapping', summary)
    if measured:
        atomic(folder/'resource-observation.json', encoded(measured, True))
        files.append('resource-observation.json')
    target=folder
    results=c.get('genome_results')
    if results:
        parent=Path(results)/'reports'
        require(parent.resolve()==h.root/'Results'/rid/'reports','Некорректный каталог публикации мониторинга')
        target=parent/'Monitoring'
        tmp=Path(tempfile.mkdtemp(prefix='.monitor-',dir=parent))
        try:
            for filename in files: link_or_copy(folder/filename,tmp/filename)
            tmp.rename(target)
        finally:
            if tmp.exists(): shutil.rmtree(tmp)
    for name in files:
        bridge.register(h,c,artifact(h.root,target/name,kind='monitor.'+name.split('.')[0]))
    c['monitoring_path']=str(target/'summary.json')
    bridge.save(context,c)
    print('Мониторинг:',target/'summary.json')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest='action',required=True)
    for name in ('sample','finish'):
        cmd=sub.add_parser(name)
        cmd.add_argument('--context',type=Path,required=True)
        cmd.add_argument('--folder',type=Path,required=True)
        if name=='sample':
            cmd.add_argument('--pid',type=int,required=True)
            cmd.add_argument('--interval',type=float,default=.5)
    a=p.parse_args()
    if a.action=='sample':
        c,h=bridge.context(a.context)
        require(.05<=a.interval<=30,'Интервал мониторинга должен быть от 0,05 до 30 секунд')
        collect(a.folder,h.root,c['run_id'],a.pid,a.interval)
    else: finish(a.context,a.folder)


if __name__=='__main__': main()
