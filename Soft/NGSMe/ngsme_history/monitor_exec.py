"""Preserve an argv, standard streams and exit status while collecting Linux wait4 accounting."""
import os
from pathlib import Path
import signal
import subprocess
import sys

from .monitor_events import clock,command,process_key


def redirection(fd):
    try:
        path=os.readlink('/proc/self/fd/'+str(fd))
        return path if path.startswith('/') and path!='/dev/null' else None
    except OSError: return None


def append_mode(fd):
    try:
        flags=next(l.split()[1] for l in Path(f'/proc/self/fdinfo/{fd}').read_text().splitlines() if l.startswith('flags:'))
        return bool(int(flags,8)&os.O_APPEND)
    except (OSError,ValueError,StopIteration): return False


def main(argv):
    source,*args=argv
    start=clock()
    proc=subprocess.Popen(args)
    key=process_key(proc.pid)
    def forward(sig,_):
        try: os.kill(proc.pid,sig)
        except ProcessLookupError: pass
    prior={sig:signal.signal(sig,forward) for sig in (signal.SIGTERM,signal.SIGINT)}
    try:
        _,status,usage=os.wait4(proc.pid,0)
        end=clock()
        proc.returncode=os.waitstatus_to_exitcode(status)
    finally:
        for sig,old in prior.items(): signal.signal(sig,old)
    child=dict(key=key,pid=proc.pid,start_ns=start,end_ns=end,exit_code=proc.returncode,
               wait4_peak_bytes=usage.ru_maxrss*1024)
    command(Path(args[0]).name,[args],os.getcwd(),[child],redirection(1),redirection(2),source,
            stdout_append=append_mode(1),stderr_append=append_mode(2))
    return proc.returncode if proc.returncode>=0 else 128-proc.returncode


if __name__=='__main__': sys.exit(main(sys.argv[1:]))
