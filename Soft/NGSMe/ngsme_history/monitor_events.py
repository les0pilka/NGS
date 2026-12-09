"""Run-scoped events and kernel exit measurements. Inactive outside a monitored cycle."""
import json
import os
from pathlib import Path
import stat
import sys
import threading
import time
import uuid
from contextlib import contextmanager

from .writer import masked_argv


def clock():
    return time.clock_gettime_ns(time.CLOCK_BOOTTIME) if hasattr(time,'CLOCK_BOOTTIME') else time.monotonic_ns()


def folder():
    name=os.environ.get('NGSME_MONITOR_DIR')
    return Path(name) if name else None


def event(kind,**values):
    root=folder()
    if root is None: return
    # Multiple mapping workers publish one complete line under a short advisory lock.
    import fcntl
    row=dict(event=kind,t=clock(),**values)
    data=(json.dumps(row,ensure_ascii=True,separators=(',',':'),allow_nan=False)+'\n').encode()
    with (root/'events.jsonl').open('ab') as out:
        fcntl.flock(out,fcntl.LOCK_EX)
        try:
            out.write(data)
            out.flush()
        finally: fcntl.flock(out,fcntl.LOCK_UN)


def stat_row(pid):
    try:
        data=Path('/proc',str(pid),'stat').read_bytes()
        end=data.rindex(b')')
        fields=data[end+2:].split()
        return (int(fields[1]),int(fields[19]),int(fields[21]),
                data[data.index(b'(')+1:end].decode('utf8','replace'),fields[0])
    except (OSError,ValueError,IndexError): return None


def process_key(pid):
    row=stat_row(pid)
    return f'{pid}:{row[1]}' if row else f'{pid}:unknown'


def driver():
    try: return masked_argv([os.fsdecode(a) for a in Path('/proc/self/cmdline').read_bytes().split(b'\0') if a])
    except OSError: return masked_argv([sys.executable,*sys.argv])


def native_argv(argv):
    if not folder(): return argv
    return [sys.executable,'-I','-m','ngsme_history.monitor_exec','native',*map(str,argv)]


def request_sample(root, wait=False):
    """Wake the regular collector, optionally letting it measure before the step closes."""
    requested=clock()
    try:
        fd=os.open(root/'sample-now',os.O_WRONLY|os.O_NONBLOCK|os.O_NOFOLLOW)
        try:
            if not stat.S_ISFIFO(os.fstat(fd).st_mode): return
            os.write(fd,b'.')
        finally: os.close(fd)
    except OSError:
        return  # Old, unavailable or busy collector; scheduled sampling still applies.
    if wait:
        deadline=time.monotonic()+.20
        while time.monotonic()<deadline:
            try:
                if int((root/'sample-at').read_bytes())>=requested: return
            except (OSError,ValueError): pass
            time.sleep(.005)


def history(c,kind,payload,step):
    root=folder()
    if not root or c['run_id']!=os.environ.get('NGSME_MONITOR_RUN'): return
    if kind=='step.started':
        stage=payload['step_key']
        lane=c.get('genome_job') if stage in ('reads.validate_count','reads.trim','qc.fastqc','qc.interpret','qc.compare',
                                              'qc.fastqc.after','qc.interpret.after') else None
        event('step.start',id=step,stage=stage,lane=lane,
              phase=os.environ.get('NGSME_MONITOR_PHASE',''),branch=c['branch_id'],
              driver=driver(),cwd=os.getcwd(),process=process_key(os.getpid()))
        request_sample(root)
    elif kind=='step.finished':
        if payload['status'] not in ('skipped','blocked'): request_sample(root,wait=True)
        event('step.end',id=step,status=payload['status'])
        file_sizes((Path(c['project'])/a['location']['path'] for a in payload['output_artifacts']
                    if a['location']['type']=='project_relative'),'step.finished')
    elif kind=='decision.recorded':
        event('decision',id=payload['decision_id'],driver=driver(),cwd=os.getcwd(),
              process=process_key(os.getpid()),lane=c.get('genome_job'),branch=c['branch_id'])


@contextmanager
def task(stage,unit):
    if not folder():
        yield
        return
    token=uuid.uuid4().hex
    event('task.start',id=token,stage=stage,unit=str(unit))
    status='failed'
    try:
        yield
        status='succeeded'
    finally: event('task.end',id=token,status=status)


def file_sizes(paths,reason):
    if not folder(): return
    entries=[]
    for path in paths:
        p=Path(path)
        if p.is_symlink() or not p.is_file(): continue
        try: st=p.stat()
        except FileNotFoundError: continue
        entries.append([str(p.absolute()),st.st_dev,st.st_ino,st.st_size,st.st_blocks*512])
    if entries: event('file.sizes',files=entries,reason=reason)


class ExitMeasurement:
    """One reaper per directly launched child, including sub-sampling-interval commands."""
    def __init__(self,proc,started):
        self.proc=proc
        self.data=dict(pid=proc.pid,key=process_key(proc.pid),start_ns=started)
        self.thread=threading.Thread(target=self.wait,name='NGSMe-child-exit')
        self.thread.start()

    def wait(self):
        _,status,usage=os.wait4(self.proc.pid,0)
        self.data.update(end_ns=clock(),exit_code=os.waitstatus_to_exitcode(status),
                         wait4_peak_bytes=int(usage.ru_maxrss)*1024)
        self.proc.returncode=self.data['exit_code']


def command(label,pipeline,cwd,children,stdout=None,stderr=None,source='runner',**redirection):
    if folder():
        event('command',label=label,pipeline=[masked_argv(list(a)) for a in pipeline],cwd=str(cwd),
              stdout=str(stdout) if stdout else None,stderr=str(stderr) if stderr else None,
              children=children,source=source,phase=os.environ.get('NGSME_MONITOR_PHASE',''),**redirection)
