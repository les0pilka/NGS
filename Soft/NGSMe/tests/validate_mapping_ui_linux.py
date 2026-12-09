"""0.5.3 real whole-file SeqMap batch + PTY: success, Q, Ctrl+C, preparation.

Run with the installed Analyzer Python; --root is an isolated NGSMe checkout.
Retains deterministic control reads, references, terminal captures and history.
Does not use or modify the user's human FASTQ/FASTA.
"""
import argparse
import fcntl
import json
import os
from pathlib import Path
import pty
import random
import select
import signal
import struct
import termios
import time

from ngsme_history.writer import History

DRIVER = r'''
source "$TEST_SCRIPT"
trap cleanup EXIT
trap 'exit 130' INT
trap 'exit 143' TERM
init_screen
CURRENT_PROJECT="$TEST_PROJECT"
draw_window; line 10 'Проверка картирования'
line "$((HEIGHT-2))" '[1] Запустить | [0] Отмена'
read_input 'Действие: '
mapping_run_interactive "$TEST_CONFIG"; rc=$?
printf 'RESULT_CODE=%s\n' "$rc"
if (( rc != 130 )); then pause_screen; fi
project_menu
'''


def process_tree(root):
    entries={}
    for p in Path('/proc').iterdir():
        if not p.name.isdigit(): continue
        try:
            parent=int(next(x.split()[1] for x in (p/'status').read_text().splitlines() if x.startswith('PPid:')))
            entries[int(p.name)]=(parent,(p/'cmdline').read_bytes().split(b'\0'))
        except (OSError,StopIteration): continue
    owned={root}; old=-1
    while old!=len(owned):
        old=len(owned);owned.update(pid for pid,(parent,_) in entries.items() if parent in owned)
    return {pid:cmd for pid,(_,cmd) in entries.items() if pid in owned}


def run_case(root, project, cfg, case):
    before=set((project/'Mapping').glob('*'))
    pid,fd=pty.fork()
    if pid==0:
        env=dict(os.environ,TERM='xterm',LANG='C.UTF-8',TEST_SCRIPT=str(root/'ngsme.sh'),
                 TEST_PROJECT=str(project),TEST_CONFIG=str(cfg))
        os.execve('/bin/bash',['bash','-c',DRIVER],env)
    fcntl.ioctl(fd,termios.TIOCSWINSZ,struct.pack('HHHH',24,80,0,0))
    data=bytearray(); finished=False; native=None; natives=[]
    def pump():
        if select.select([fd],[],[],.03)[0]:
            try: data.extend(os.read(fd,65536))
            except OSError: pass
    def until(text,timeout=90):
        deadline=time.monotonic()+timeout
        while text.encode() not in data:
            pump()
            if time.monotonic()>deadline: raise RuntimeError('Missing terminal state: '+text)
    try:
        until('Действие: ');os.write(fd,b'1\n')
        until('КАРТИРОВАНИЕ — выполняется')
        frame=bytes(data).rsplit(b'\x1b[2J',1)[-1]
        assert '[1] Запустить'.encode() not in frame
        if case=='prepare-q':
            until('Проверка FASTQ и референса; подготовка входных файлов')
            deadline=time.monotonic()+10
            while not set((project/'Mapping').glob('*'))-before:
                pump();assert time.monotonic()<deadline
            os.write(fd,b'q')
        elif case in ('q','ctrl-c'):
            deadline=time.monotonic()+30
            while len(natives)<4:
                natives=[]
                for candidate,args in process_tree(pid).items():
                    if args and args[0].endswith(b'/seqmap') and b'/output_all_matches' in args:
                        natives.append(candidate)
                pump();assert time.monotonic()<deadline,'SeqMap did not stay active'
            native=natives[0]
            os.write(fd,b'q' if case=='q' else b'\x03')
        if case!='ctrl-c':
            if case=='success':
                until('Нажмите любую клавишу');os.write(fd,b'\n')
            until('Выберите действие: ')
            assert 'ПРОЕКТ:'.encode() in data
            os.write(fd,b'0\n')
        deadline=time.monotonic()+30
        while time.monotonic()<deadline:
            pump();ended,status=os.waitpid(pid,os.WNOHANG)
            if ended:
                finished=True;exit_code=os.waitstatus_to_exitcode(status);break
        assert finished,'NGSMe did not finish'
        assert exit_code==(130 if case=='ctrl-c' else 0),(case,exit_code)
        if case=='ctrl-c': assert 'NGSMe завершён по Ctrl+C.'.encode() in data
        for candidate in natives:
            assert not Path('/proc',str(candidate)).exists(),'SeqMap survived cancellation'
        assert not (project/'.ngsme.lock').exists()
        fresh=set((project/'Mapping').glob('*'))-before
        assert len(fresh)==1,(case,fresh)
        directory=fresh.pop();report=json.loads((directory/'mapping-report.json').read_text())
        assert report['status']==('succeeded' if case=='success' else 'cancelled'),report
        if case=='success':
            assert report['merge']['records']==800
            assert b'[OK] SE sample0.fastq' in data and b'SE sample3.fastq' in data
            assert b'J000' not in data and b'part0' not in data
            assert '[\\\\]'.encode() not in data
            assert 'Индикатор показывает ожидание процесса'.encode() not in data
        state,_,damage=History(project).read(verify=True)
        assert damage is None
        assert not state.steps.keys()-state.finished.keys()
        return {'case':case,'status':report['status'],'process_exit_code':exit_code,
                'native_mapper_pid':native,'native_mapper_pids':natives,'history_valid':True,'lock_released':True,
                'directory':str(directory)}
    finally:
        if not finished:
            try: os.kill(pid,signal.SIGINT)
            except ProcessLookupError: pass
            deadline=time.monotonic()+20
            while time.monotonic()<deadline:
                pump()
                if os.waitpid(pid,os.WNOHANG)[0]: break
            else: os.kill(pid,signal.SIGKILL);os.waitpid(pid,0)
        (project/(case+'-terminal.ansi')).write_bytes(data)
        os.close(fd)


def main():
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);args=p.parse_args()
    root=args.root.resolve(); project=root/'projects'/('Mapping UI '+str(time.time_ns()))
    (project/'FastQ').mkdir(parents=True);(project/'FASTA').mkdir()
    rng=random.Random(511); table=bytes(b'ACGT'[i%4] for i in range(256))
    sequence=rng.randbytes(50000).translate(table)
    small=project/'FASTA/small.fa';small.write_bytes(b'>control\n'+sequence+b'\n')
    large=project/'FASTA/large.fa'
    with large.open('wb') as f:
        f.write(b'>control\n'+sequence+b'\n')
        for _ in range(120):
            f.write(rng.randbytes(1_000_000).translate(table)+b'\n')
    reads=project/'FastQ/R1.fastq'
    with reads.open('wb') as f:
        for i in range(200):
            seq=sequence[100+i*200:200+i*200]
            f.write(f'@read{i}\n'.encode()+seq+b'\n+\n'+100*b'I'+b'\n')
    reads_files=[]
    for index in range(4):
        p=project/'FastQ'/f'sample{index}.fastq';p.write_bytes(reads.read_bytes());reads_files.append(p)
    results=[]
    for case in ('success','q','ctrl-c','prepare-q'):
        cfg=project/(case+'.json');cfg.write_text(json.dumps(dict(tool='seqmap',mode='se',
            jobs=[dict(r1=str(path),label='part'+str(i)) for i,path in enumerate(reads_files)],
            reference=str(small if case=='success' else large),organism='Synthetic control',
            assembly='terminal-test',sample_id=case,threads=1,parallel_jobs=2 if case=='success' else 4,
            options={'available_memory_mb':256})))
        result=run_case(root,project,cfg,case);results.append(result)
        print(json.dumps(result,ensure_ascii=False),flush=True)
    out={'project':str(project),'cases':results}
    (project/'validation.json').write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n')
    print('Validated real terminal cases:',len(results),flush=True)


if __name__=='__main__': main()
