"""Run the full-cycle display around a short foreground task in a Linux PTY."""
import os
from pathlib import Path
import json
import re
import shutil
import subprocess
import tempfile
import unicodedata
import unittest


ROOT = Path(__file__).resolve().parents[1]
DRIVER = r'''
source "$NGSME_TEST_ROOT/ngsme.sh"
trap cleanup EXIT
init_screen
CURRENT_PROJECT=$NGSME_TEST_PROJECT
work() {
    [[ ! -t 0 ]] || return 99
    printf 'diagnostic\033[2J-marker\n' >&2
    printf 'normal output\n'
    case $NGSME_TEST_MODE in
        wrap) MESSAGE=$NGSME_TEST_MESSAGE; printf '%s\n' "$NGSME_TEST_TAIL"; return 7 ;;
        error) return 7 ;;
        interrupt) trap cycle_cancel INT; kill -INT "$$" ;;
    esac
    MESSAGE='Test complete'
}
cycle_run_screen work
rc=$?
[[ $NGSME_TEST_MODE == wrap ]] || line 15 "foreground message=$MESSAGE"
exit "$rc"
'''


@unittest.skipUnless(os.name == 'posix' and shutil.which('script'), 'Requires a Linux terminal')
class CycleExecutionDisplayTests(unittest.TestCase):
    def execute(self, mode, expected_rc, columns=80, **settings):
        with tempfile.TemporaryDirectory(prefix='ngsme cycle ui ') as folder:
            project = Path(folder)
            (project / 'logs').mkdir()
            driver = project / 'driver.sh'
            driver.write_text(DRIVER, encoding='utf-8')
            env = dict(os.environ, TERM='xterm', LANG='C.UTF-8', NGSME_TEST_ROOT=str(ROOT),
                       NGSME_TEST_PROJECT=folder, NGSME_TEST_DRIVER=str(driver), NGSME_TEST_MODE=mode,
                       NGSME_TEST_COLUMNS=str(columns), **settings)
            proc = subprocess.run(['script', '-qec', 'stty rows 24 cols "$NGSME_TEST_COLUMNS"; exec bash "$NGSME_TEST_DRIVER"', '/dev/null'],
                                  stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                  env=env, timeout=12)
            screen = proc.stdout.decode('utf-8')
            self.assertEqual(proc.returncode, expected_rc, screen)
            self.assertEqual(screen.count('\x1b[?1049h'), 1)
            self.assertEqual(screen.count('\x1b[?1049l'), 1)
            transcript, = (project / 'logs').glob('full-cycle-console-*.log')
            log = transcript.read_text(encoding='utf-8')
            self.assertIn('diagnostic\x1b[2J-marker', log)
            self.assertIn('normal output', log)
            self.assertNotIn('diagnostic\x1b', screen)
            self.assertNotIn('\x1b[?1049l', log)
            return screen

    def test_success_preserves_foreground_message_and_shows_safe_log(self):
        screen = self.execute('success', 0)
        self.assertIn('diagnostic-marker', screen)
        self.assertIn('foreground message=Test complete', screen)

    def test_error_keeps_diagnostics_and_exit_code(self):
        screen = self.execute('error', 7)
        self.assertIn('код 7', screen)
        self.assertIn('diagnostic-marker', screen)

    def test_complete_log_paths_wrap_inside_result_and_recent_messages(self):
        path = '/home/user/projects/NGSMe/projects/Образец 样本/logs/full-cycle-20261122-213337-qsmLmn.log'
        message = 'Полный цикл остановлен. Подробности: ' + path
        tail = 'SeqMap J0002: ' + path.replace('full-cycle-', 'seqmap-worker-')
        for columns in (60, 100):
            with self.subTest(columns=columns):
                screen = self.execute('wrap', 7, columns, NGSME_TEST_MESSAGE=message, NGSME_TEST_TAIL=tail)
                frame = screen.split('\x1b[0m')[-2].rsplit('\x1b[2J', 1)[1]
                width = columns - 2
                for row in range(10, 21):
                    self.assertIn(f'\x1b[{row};1H|\x1b[{row};{width}H|', frame)
                body = {}
                for pos, text in re.findall(r'\x1b\[(\d+);3H([^\x1b]*)', frame):
                    size = sum(2 if unicodedata.east_asian_width(c) in ('F', 'W') else 1 for c in text)
                    self.assertLessEqual(size, width-4)
                    body[int(pos)] = text.rstrip()
                split = next(row for row, value in body.items() if value == 'Последние сообщения')
                self.assertGreater(split, 13)
                self.assertEqual(''.join(body[row] for row in range(12, split)), message)
                self.assertIn(tail, ''.join(body[row] for row in range(split + 1, 21)))

    def test_interrupt_restores_real_terminal(self):
        screen = self.execute('interrupt', 130)
        self.assertIn('NGSMe завершён по Ctrl+C.', screen)

    def test_resize_during_execution_and_restore_terminal_settings(self):
        import fcntl
        import pty
        import select
        import signal
        import struct
        import termios
        import time

        driver = r'''
source "$NGSME_TEST_ROOT/ngsme.sh"
trap cleanup EXIT
trap 'exit 130' INT
init_screen
CURRENT_PROJECT=$NGSME_TEST_PROJECT
work() {
    printf 'resize-test is running\n'
    while [[ ! -f $CURRENT_PROJECT/finish ]]; do sleep 0.1; done
}
cycle_run_screen work
'''
        for interrupt in (False, True):
            with self.subTest(interrupt=interrupt), tempfile.TemporaryDirectory() as folder:
                project = Path(folder)
                (project / 'logs').mkdir()
                master, slave = pty.openpty()

                def resize(rows, cols):
                    fcntl.ioctl(master, termios.TIOCSWINSZ, struct.pack('HHHH', rows, cols, 0, 0))

                def attach_terminal():
                    os.setsid()
                    fcntl.ioctl(0, termios.TIOCSCTTY, 0)

                resize(24, 80)
                original = termios.tcgetattr(slave)
                self.assertTrue(original[3] & termios.ECHO)
                env = dict(os.environ, TERM='xterm', LANG='C.UTF-8', NGSME_TEST_ROOT=str(ROOT),
                           NGSME_TEST_PROJECT=folder)
                proc = subprocess.Popen(['bash', '-c', driver], stdin=slave, stdout=slave,
                                        stderr=slave, env=env, preexec_fn=attach_terminal)
                data = bytearray()
                offset = 0

                def expect(label):
                    nonlocal offset
                    needle = label.encode()
                    end = time.monotonic() + 8
                    while data.find(needle, offset) < 0:
                        delay = end - time.monotonic()
                        if delay <= 0 or not select.select([master], [], [], delay)[0]:
                            self.fail(f'Missing terminal output {label!r}: {data[-1400:].decode(errors="replace")}')
                        data.extend(os.read(master, 65536))
                    offset = data.index(needle, offset) + len(needle)

                try:
                    expect('resize-test is running')
                    self.assertFalse(termios.tcgetattr(slave)[3] & termios.ECHO)
                    resize(20, 50)
                    expect('обработка идёт')
                    compact = data[:offset].rsplit(b'\x1b[2J', 1)[-1]
                    self.assertIn(b'\x1b[20;1H+' + b'-' * 46 + b'+', compact)
                    resize(30, 100)
                    expect('ПОЛНЫЙ ЦИКЛ — ВЫПОЛНЕНИЕ')
                    expect('resize-test is running')
                    expanded = data[:offset].rsplit(b'\x1b[2J', 1)[-1]
                    self.assertIn(b'NGSMe  |  v', expanded)
                    self.assertIn(b'\x1b[30;1H+' + b'-' * 96 + b'+', expanded)
                    self.assertNotIn(b'\x1b[?1049l', data)
                    if interrupt:
                        os.write(master, b'\x03')
                    else:
                        (project / 'finish').touch()
                    expect('\x1b[?25h\x1b[2J\x1b[H\x1b[?1049l')
                    self.assertEqual(proc.wait(timeout=5), 130 if interrupt else 0)
                    self.assertEqual(termios.tcgetattr(slave), original)
                finally:
                    if proc.poll() is None:
                        os.killpg(proc.pid, signal.SIGKILL)
                        proc.wait(timeout=5)
                    os.close(master)
                    os.close(slave)

    def test_analyzer_pages_and_details_keep_frame_and_colors(self):
        from fastqc_analyzer import analyze
        with tempfile.TemporaryDirectory(prefix='ngsme report ui ') as folder:
            result = analyze(ROOT / 'tests/fixtures/fastqc/empty_fastqc.zip')
            path = Path(folder) / 'analysis.json'
            path.write_text(json.dumps(result), encoding='utf-8')
            env = dict(os.environ, TERM='xterm', LANG='C.UTF-8', REPORT_JSON=str(path))
            env.pop('NO_COLOR', None)
            command = 'stty rows 24 cols 80; exec python3 -B -m fastqc_analyzer render --input "$REPORT_JSON" --window'
            proc = subprocess.run(['script', '-qec', command, '/dev/null'], cwd=ROOT,
                                  input='д\nн\nп\nк\n0\n'.encode(), env=env, timeout=12,
                                  stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            screen = proc.stdout.decode('utf-8')
            self.assertEqual(proc.returncode, 0, screen)
            self.assertNotIn('\x1b[2J', screen)
            self.assertNotIn('\x1b[?1049l', screen)
            self.assertIn('Кратко · Страница 2/', screen)
            self.assertIn('Подробно · Страница 1/', screen)
            self.assertGreaterEqual(screen.count('Кратко · Страница 1/'), 3)
            self.assertIn('\x1b[34m', screen)
