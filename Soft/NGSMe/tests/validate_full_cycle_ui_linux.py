"""Exercise the real NGSMe full-cycle menu in a Linux PTY with disposable projects.

Run with the Analyzer Python installed for the NGSMe build being tested.
"""
import argparse
import errno
import fcntl
import json
import os
from pathlib import Path
import pty
import re
import select
import shutil
import signal
import struct
import sys
import tempfile
import termios
import time


class Terminal:
    def __init__(self, root, rows, columns):
        self.data = bytearray()
        self.offset = 0
        self.pid, self.fd = pty.fork()
        if self.pid == 0:
            fcntl.ioctl(0, termios.TIOCSWINSZ, struct.pack('HHHH', rows, columns, 0, 0))
            os.chdir(root)
            env = dict(os.environ, TERM='xterm-256color', LC_ALL='C.UTF-8',
                       NGSME_ANALYZER_PYTHON=sys.executable, NGSME_HOME=str(root/'app-data'))
            os.execve('/bin/bash', ['bash', str(root/'ngsme.sh')], env)
        self.rows = rows
        self.width = min(100, columns - 2)

    def wait(self, label, *, framed=True, timeout=30):
        needle = label.encode()
        deadline = time.monotonic() + timeout
        while self.data.find(needle, self.offset) < 0:
            if framed and b'\x1b[?1049l' in self.data:
                raise AssertionError(f'NGSMe switched out of its window before {label!r}')
            remaining = deadline - time.monotonic()
            if remaining <= 0 or not select.select([self.fd], [], [], remaining)[0]:
                last = self.data[-1800:].decode(errors='replace')
                last = re.sub(r'\x1b\[[\d;?]*[a-zA-Z]', '\n', last)
                tail = [line.strip() for line in last.splitlines() if line.strip()]
                raise AssertionError(f'Timed out waiting for {label!r}: {tail[-9:]}')
            try:
                data = os.read(self.fd, 65536)
            except OSError as exc:
                if exc.errno != errno.EIO:
                    raise
                data = b''
            if not data:
                raise AssertionError(f'NGSMe exited before {label!r}')
            self.data.extend(data)
        self.offset = self.data.index(needle, self.offset) + len(needle)
        if framed:
            assert b'\x1b[?1049l' not in self.data, 'left the alternate screen prematurely'
            assert b'\x1b[?1049h' in self.data, 'never entered the alternate screen'
            frame = self.data[:self.offset].rsplit(b'\x1b[2J', 1)[-1]
            assert b'NGSMe  |  v' in frame and b'NN   NN' in frame, f'header missing at {label!r}'
            bottom = f'\x1b[{self.rows};1H+' + '-' * (self.width - 2) + '+'
            assert bottom.encode() in frame, f'bottom border missing at {label!r}'

    def send(self, value):
        os.write(self.fd, (value + '\n').encode())

    def answer(self, prompt, value):
        self.wait(prompt)
        self.send(value)

    def resize(self, rows, columns):
        fcntl.ioctl(self.fd, termios.TIOCSWINSZ, struct.pack('HHHH', rows, columns, 0, 0))
        self.rows, self.width = rows, min(100, columns - 2)

    def exited(self):
        self.wait('\x1b[?1049l', framed=False)
        _, status = os.waitpid(self.pid, 0)
        assert os.waitstatus_to_exitcode(status) == 0, status

    def close(self):
        try:
            if os.waitpid(self.pid, os.WNOHANG)[0] == 0:
                os.killpg(self.pid, signal.SIGKILL)
                os.waitpid(self.pid, 0)
        except (ChildProcessError, ProcessLookupError):
            pass
        finally:
            os.close(self.fd)


def exercise(root, rows, columns, check_plan):
    term = Terminal(root, rows, columns)
    try:
        term.answer('Введите цифру и нажмите Enter', '3')
        term.answer('Номер проекта:', '1')
        term.answer('Выберите действие:', '6')
        term.answer('Выбор:', '1')
        term.wait('ПОЛНЫЙ ЦИКЛ — НАСТРОЙКА')
        term.answer('Триммер', 'fastp')
        term.answer('Картировщик', 'bwa')
        term.answer('Коллер', 'freebayes')
        term.answer('Общий идентификатор образца', '')
        term.answer('Разметка FASTQ', '')
        term.wait('Общий референс FASTA')
        term.wait('target-01.fna')
        term.send('>')
        term.wait('Страница 2/')
        term.send('<')
        term.wait('Страница 1/')
        term.send('missing reference.fna')
        term.wait('missing reference.fna')
        term.wait('target-01.fna')
        term.send('1')
        if check_plan and rows == 30:
            term.answer('Перекалибровка качеств', 'skip')
            term.answer('Все дорожки принадлежат', '2')
            term.answer('sample_R2.fastq', 'lib1')
            term.answer('second_R2.fastq', 'lib2')
            for prompt in ('Платформа:', 'Библиотека:', 'JSON метаданных', 'Тип исследования',
                           'JSON порогов', 'Минимальная длина', 'BWA aln:', 'Длина затравки',
                           'Плоидность', 'Минимум прочтений', 'BED областей'):
                term.answer(prompt, '')
            term.answer('Общий предел CPU', '2')
            for prompt in ('Предел RAM', 'Максимум одновременных', 'Максимум потоков'):
                term.answer(prompt, '')
            term.answer('Экономить место?', '1')
            term.wait('ПЛАН ПОЛНОГО ЦИКЛА', timeout=120)
            term.answer('Действие:', '0')
        else:
            term.answer('Перекалибровка качеств', 'q')
        term.answer('Выберите действие:', '6')
        term.answer('Выбор:', '2')
        term.answer('Путь к JSON настроек:', 'missing cycle.json')
        term.answer('Нажмите любую клавишу', '')
        if check_plan and rows == 24:
            term.answer('Выберите действие:', '6')
            term.answer('Выбор:', '2')
            term.answer('Путь к JSON настроек:', 'projects/Sample UI/settings.json')
            term.wait('ПЛАН ПОЛНОГО ЦИКЛА', timeout=120)
            term.wait('[>] Далее')
            frame = term.data[:term.offset].rsplit(b'\x1b[2J', 1)[-1].decode()
            count = int(re.search(r'Страница 1/(\d+)', frame)[1])
            assert count > 1
            for page in range(2, count + 1):
                term.answer('Действие:', '>')
                term.wait(f'Страница {page}/{count}')
            term.answer('Действие:', '<')
            term.wait(f'Страница {count - 1}/{count}')
            for prefix in ('sample', 'second'):
                for mate in ('R1', 'R2'):
                    assert f'{prefix}_{mate}.fastq'.encode() in term.data
            term.answer('Действие:', '0')
        term.answer('Выберите действие:', '6')
        term.answer('Выбор:', '3')
        term.wait('ПОЛНЫЙ ЦИКЛ — подготовка прочтений')
        term.answer('Выбор:', '0')
        term.answer('Выберите действие:', '0')
        term.answer('Номер проекта:', '0')
        term.answer('Введите цифру и нажмите Enter', '0')
        term.exited()
        assert not re.search(rb'\bJ\d{4,}\b', term.data), 'A menu or preview displayed an internal job ID'
    finally:
        term.close()


def exercise_small_window(root):
    for grow in (True, False):
        term = Terminal(root, 20, 50)
        try:
            term.wait('увеличьте окно до 60×24', framed=False)
            assert b'\x1b[?1049h' in term.data and b'\x1b[?1049l' not in term.data
            if grow:
                term.resize(24, 80)
                term.answer('Введите цифру и нажмите Enter', '0')
            else:
                os.write(term.fd, b'q')
            term.exited()
        finally:
            term.close()


def main():
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument('--source', type=Path, default=Path(__file__).resolve().parents[1])
    args.add_argument('--inventory', type=Path, help='installed tools.tsv; also exercise the plan using real programs')
    args = args.parse_args()
    source = args.source.resolve()
    with tempfile.TemporaryDirectory(prefix='ngsme-full-cycle-ui-') as work:
        root = Path(work)
        shutil.copy2(source/'ngsme.sh', root/'ngsme.sh')
        (root/'lib').symlink_to(source/'lib', target_is_directory=True)
        project = root/'projects'/'Sample UI'
        for subdir in ('FastQ', 'FASTA'):
            (project/subdir).mkdir(parents=True)
        for prefix in ('sample', 'second'):
            for mate in (1, 2):
                (project/'FastQ'/f'{prefix}_R{mate}.fastq').write_text(f'@{prefix}/{mate}\nACGT\n+\nIIII\n')
        for index in range(1, 31):
            (project/'FASTA'/f'target-{index:02d}.fna').write_text('>target\nACGTACGT\n')
        if args.inventory:
            (root/'app-data').mkdir()
            shutil.copyfile(args.inventory, root/'app-data'/'tools.tsv')
            config = dict(schema_version='2.0.0', sample_id='Sample', trimmer='fastp',
                          mapper='bwa', caller='bcftools', reference='FASTA/target-01.fna',
                          bqsr='skip', metadata={'study_type': 'WGS'}, resources={'cpu': 2})
            (project/'settings.json').write_text(json.dumps(config))
        exercise_small_window(root)
        print('OK: compact 50×20, resize to 80×24 and exit using Q')
        for rows, columns in ((24, 60), (24, 80), (30, 120)):
            exercise(root, rows, columns, args.inventory is not None and columns >= 80)
            print(f'OK: {columns}×{rows}, wizard, reference pages, cancellation, JSON, preparation and exit')


if __name__ == '__main__':
    main()
