"""Drive the actual Bash menu in a Linux PTY; capture all bytes, not a CLI substitute."""
import argparse
import fcntl
import os
from pathlib import Path
import pty
import select
import struct
import subprocess
import termios
import time


def main():
    p = argparse.ArgumentParser()
    p.add_argument('app'); p.add_argument('cwd'); p.add_argument('output')
    p.add_argument('--legacy',action='store_true')
    p.add_argument('--columns',type=int,default=80)
    args = p.parse_args()
    master, slave = pty.openpty()
    fcntl.ioctl(slave, termios.TIOCSWINSZ, struct.pack('HHHH', 24, args.columns, 0, 0))
    env = dict(os.environ, TERM='xterm', LANG='C.UTF-8')
    process = subprocess.Popen(['bash', args.app], cwd=args.cwd, env=env,
                               stdin=slave, stdout=slave, stderr=slave, start_new_session=True)
    os.close(slave)
    log = bytearray(); pending = bytearray()
    def until(marker):
        deadline = time.monotonic() + 30
        while marker.encode() not in pending:
            if time.monotonic() > deadline: raise RuntimeError('Missing UI prompt: ' + marker)
            if select.select([master], [], [], .1)[0]:
                chunk = os.read(master, 65536)
                log.extend(chunk); pending.extend(chunk)
        pending.clear()
    try:
        for prompt, answer in [('Введите цифру', '3\n'), ('Номер проекта', '1\n'),
                ('Выберите действие', '5\n'), ('Номера отчётов', '1 2\n'),
                ('Режим анализа', '2\n'), ('Отчёт R1', '1\n'), ('Количество вариантов', '0\n')]:
            until(prompt); os.write(master, answer.encode())
        deadline = time.monotonic() + 90
        pages = 0; full=False; summary_seen=False
        while time.monotonic() < deadline:
            if select.select([master], [], [], .1)[0]:
                chunk = os.read(master, 65536); log.extend(chunk); pending.extend(chunk)
            if not args.legacy and '0 — закрыть:'.encode() in pending:
                pages += 1
                if full:
                    answer='0\n'
                elif 'РЕКОМЕНДАЦИЯ'.encode() in pending or 'Существенных показаний'.encode() in pending:
                    summary_seen=True; full=True; answer='п\n'
                else: answer='\n'
                pending.clear(); os.write(master,answer.encode())
            elif 'Нажмите'.encode() in pending:
                pending.clear(); os.write(master, b'\n')
            elif 'Выберите действие'.encode() in pending:
                pending.clear(); os.write(master, b'0\n'); break
        else: raise RuntimeError('Analyzer screen did not return')
        until('Номер проекта'); os.write(master, b'0\n')
        until('Введите цифру'); os.write(master, b'0\n')
        process.wait(timeout=10)
        if not args.legacy:
            assert summary_seen and full and pages>1
            text=log.decode('utf-8')
            assert all(x in text for x in ('Качество по позициям','Дупликация','Адаптеры','Неопределённые основания'))
        print('PTY menu completed; report pages:', pages, 'exit:', process.returncode)
    finally:
        if process.poll() is None: process.terminate(); process.wait(timeout=10)
        Path(args.output).write_bytes(log)
        os.close(master)


if __name__ == '__main__': main()
