"""Sample only descendants of the active Bash run; ignore the sampler and symlink targets."""
import json
import os
from pathlib import Path
from contextlib import contextmanager
import select
import signal
import stat
import time

from .io import atomic,encoded
from .monitor_events import clock,stat_row
from .monitor_memory import memory_sample

PAGE=os.sysconf('SC_PAGE_SIZE') if hasattr(os,'sysconf') else 4096
TICKS=os.sysconf('SC_CLK_TCK') if hasattr(os,'sysconf') else 100


def tree(root,exclude,previous):
    # /proc/<pid>/children on the main thread misses children of mapping worker threads.
    table={}
    for name in os.listdir('/proc'):
        if name.isdecimal():
            pid=int(name);row=stat_row(pid)
            if row: table[pid]=row
    children={}
    for pid,row in table.items(): children.setdefault(row[0],[]).append(pid)
    todo=[root]+[pid for pid,tick in previous.items() if pid in table and table[pid][1]==tick]
    selected={}
    while todo:
        pid=todo.pop()
        if pid==exclude or pid in selected or pid not in table: continue
        selected[pid]=table[pid]
        todo.extend(children.get(pid,[]))
    return selected


def proportional(pid):
    try:
        with open(f'/proc/{pid}/smaps_rollup','rb') as inp:
            for line in inp:
                if line.startswith(b'Pss:'): return int(line.split()[1])*1024
    except (OSError,ValueError): pass
    return None


def inventory(roots,excluded):
    found={}
    for root in roots:
        if root.is_symlink(): continue
        for folder,dirs,files in os.walk(root):
            base=Path(folder)
            dirs[:]=[d for d in dirs if base/d!=excluded and not (base/d).is_symlink()]
            for name in files:
                p=base/name
                try:
                    st=p.lstat()
                    if stat.S_ISREG(st.st_mode):
                        found[str(p)]=(st.st_dev,st.st_ino,st.st_size,st.st_blocks*512)
                except FileNotFoundError: pass
    return found


def write_line(handle,value):
    handle.write(json.dumps(value,ensure_ascii=True,separators=(',',':'))+'\n')


@contextmanager
def wake_channel(out):
    path=out/'sample-now'
    try:
        os.mkfifo(path,0o600)
        fd=os.open(path,os.O_RDWR|os.O_NONBLOCK|os.O_NOFOLLOW)
    except OSError:
        # Some mounted filesystems lack FIFOs. Keep the periodic collector available.
        yield None
        return
    try: yield fd
    finally:
        os.close(fd)
        path.unlink(missing_ok=True)


def collect(out,project,rid,root,interval):
    rootrow=stat_row(root)
    if not rootrow: raise RuntimeError('Основной процесс недоступен')
    run=project/'runs'/rid
    out.mkdir(exist_ok=True)
    live={}
    seen={}
    previous={}
    watches={run,project/'Results'/rid}
    def stop(*_):
        nonlocal stopping
        stopping=True
    stopping=False
    signal.signal(signal.SIGTERM,stop)
    signal.signal(signal.SIGINT,signal.SIG_IGN)
    begin=clock()
    disk_interval=max(2.,interval*4)
    pss_interval=max(2.,interval*4)
    header=dict(schema_version='1.0.0',run_id=rid,root_pid=root,start_ns=begin,interval_s=interval,
                disk_interval_s=disk_interval,pss_interval_s=pss_interval,tick_hz=TICKS)
    atomic(out/'capture.json',encoded(header,True))
    last_disk=last_pss=0
    # Watch paths are introduced only by this run. Past runs never enter the inventory.
    (out/'events.jsonl').touch(exist_ok=True)
    boundary=False
    with (out/'samples.jsonl').open('x') as samples,(out/'disk.jsonl').open('x') as disk,(out/'events.jsonl').open('rb') as events,wake_channel(out) as wake:
        while True:
            t=clock()
            available=memory_sample()
            flags=(out/'stop').is_file() or stopping
            rootnow=stat_row(root)
            lost=not rootnow or rootnow[1]!=rootrow[1]
            flags=flags or lost
            while True:
                offset=events.tell()
                line=events.readline()
                if not line or not line.endswith(b'\n'):
                    events.seek(offset)
                    break
                evt=json.loads(line)
                if evt['event']=='watch':
                    p=Path(evt['path']).resolve()
                    if project in p.parents: watches.add(p)
            rows=tree(root,os.getpid(),live) if not lost else {}
            live={pid:row[1] for pid,row in rows.items()}
            pss_due=flags or (t-last_pss)>=pss_interval*1e9
            if pss_due: last_pss=t
            values=[]
            for pid,(parent,tick,rss,name,state) in rows.items():
                key=f'{pid}:{tick}'
                parent_key=f'{parent}:{rows[parent][1]}' if parent in rows else None
                if key not in seen:
                    seen[key]=dict(pid=pid,key=key,parent=parent_key,name=name,
                                   kernel_start_ns=tick*10**9//TICKS,first_ns=t)
                item=seen[key]
                if item['name']!=name: item['name']=name
                item['last_ns']=t
                pss=(0 if state==b'Z' else proportional(pid)) if pss_due else None
                values.append([key,parent_key,max(0,rss)*PAGE,pss])
            write_line(samples,dict(t=t,pss_sample=pss_due,processes=values,
                                    trigger='boundary' if boundary else 'periodic',**available))
            samples.flush()
            if boundary:
                try: atomic(out/'sample-at',str(t).encode('ascii'))
                except OSError: pass  # The raw measurement is already flushed.
            if flags or t-last_disk>=disk_interval*1e9:
                found=inventory(watches,out)
                unique={v[:2]:v for v in found.values()}
                write_line(disk,dict(t=t,allocated=sum(v[3] for v in unique.values()),logical=sum(v[2] for v in unique.values()),
                                     files=[[p,*v] for p,v in found.items() if previous.get(p)!=v],
                                     gone=[p for p in previous if p not in found]))
                disk.flush()
                previous=found;last_disk=t
            if not (out/'ready').exists(): (out/'ready').touch()
            if flags: break
            delay=max(.01,interval-(clock()-t)/1e9)
            if wake is None: time.sleep(delay)
            else:
                boundary=bool(select.select([wake],[],[],delay)[0])
                if boundary: os.read(wake,65536)
    atomic(out/'identities.json',encoded(seen))
    header.update(end_ns=clock(),owner_lost=lost)
    atomic(out/'capture.json',encoded(header,True))
