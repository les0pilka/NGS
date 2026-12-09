"""Real terminal/process checks for mapping animation, Q and Ctrl+C.

The small worker replaces only biological work/history persistence; it uses the
production signal handler and a real isolated child process group.
"""
import os
from pathlib import Path
import re
import signal
import subprocess
import tempfile
import time
import unittest

if os.name == 'posix':
    import fcntl
    import pty
    import select
    import struct
    import termios

ROOT = Path(__file__).resolve().parents[1]

WORKER = r'''#!/usr/bin/env bash
source "$TEST_SCRIPT"
LOG_FILE="$TEST_AREA/worker.log"; : > "$LOG_FILE"
HISTORY_CONTEXT="$TEST_AREA/context.json"; printf '{}\n' > "$HISTORY_CONTEXT"
MAP_DIRECTORY="$TEST_AREA/result"; mkdir -p "$MAP_DIRECTORY"
MAP_INDEX=0
mapping_call() {
    printf '%s\n' "$1" >> "$TEST_AREA/history-calls"
    [[ $1 != finish ]] || printf 'cancelled\n' > "$MAP_DIRECTORY/status"
}
history_bridge() { printf 'closed\n' > "$TEST_AREA/closed"; }
trap 'mapping_signal 130' INT
trap 'mapping_signal 143' TERM
if [[ $TEST_MODE == success || $TEST_MODE == error ]]; then duration=1.0; else duration=60; fi
setsid sleep "$duration" &
MAP_PID=$!
printf '%s\n' "$MAP_PID" > "$TEST_AREA/mapper.pid"
mapping_activity 'Контрольный этап картирования'
wait "$MAP_PID"; rc=$?; MAP_PID=
if [[ $TEST_MODE == error ]]; then exit 7; fi
printf 'succeeded\n' > "$MAP_DIRECTORY/status"
exit "$rc"
'''

DRIVER = r'''
source "$TEST_SCRIPT"
trap cleanup EXIT
trap 'exit 130' INT
trap 'exit 143' TERM
init_screen
CURRENT_PROJECT="$TEST_AREA/project"; mkdir -p "$CURRENT_PROJECT"
mapping_ui_launch() {
    export NGSME_MAPPING_UI_DIR="$MAP_UI_DIRECTORY"
    exec setsid bash "$TEST_AREA/worker.sh"
}
draw_window
line 10 'Подтверждение'
line "$((HEIGHT-2))" '[1] Запустить | [0] Отмена'
read_input 'Действие: '
mapping_run_interactive "$TEST_AREA/config.json"
rc=$?
printf 'RETURN_CODE=%s\n' "$rc"
draw_window; line 10 'МЕНЮ СНОВА АКТИВНО'
read_input 'Следующее действие: '
printf 'MENU_INPUT=%s\n' "$INPUT"
'''


@unittest.skipUnless(os.name == 'posix', 'Requires a Linux terminal')
class MappingUITests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix='mapping ui ')
        self.addCleanup(self.tmp.cleanup)
        self.area = Path(self.tmp.name)
        (self.area/'worker.sh').write_text(WORKER)
        self.data = bytearray()
        self.pid = None
        self.fd = None

    def start(self, mode):
        pid, fd = pty.fork()
        if pid == 0:
            env = dict(os.environ, TERM='xterm', LANG='C.UTF-8', TEST_AREA=str(self.area),
                       TEST_SCRIPT=str(ROOT/'ngsme.sh'), TEST_MODE=mode)
            os.execve('/bin/bash', ['bash', '-c', DRIVER], env)
        self.pid, self.fd = pid, fd
        fcntl.ioctl(fd, termios.TIOCSWINSZ, struct.pack('HHHH', 24, 80, 0, 0))
        self.addCleanup(self.stop)
        self.until('Действие: ')
        os.write(fd, b'1\n')
        self.until('Контрольный этап картирования')

    def pump(self, seconds=.15):
        if select.select([self.fd], [], [], seconds)[0]:
            try: chunk = os.read(self.fd, 65536)
            except OSError: return
            self.data.extend(chunk)

    def until(self, marker, timeout=15):
        deadline = time.monotonic()+timeout
        while marker.encode() not in self.data:
            self.assertLess(time.monotonic(), deadline, self.data.decode(errors='replace')[-2500:])
            self.pump()

    def wait_exit(self, expected):
        deadline = time.monotonic()+15
        while time.monotonic() < deadline:
            self.pump()
            pid, status = os.waitpid(self.pid, os.WNOHANG)
            if pid:
                self.pid = None
                self.assertEqual(os.waitstatus_to_exitcode(status), expected)
                self.pump(.01)
                flags=termios.tcgetattr(self.fd)[3]
                self.assertTrue(flags & termios.ECHO, 'Terminal echo was not restored')
                self.assertTrue(flags & termios.ICANON, 'Terminal line input was not restored')
                return
        self.fail('Terminal did not exit')

    def stop(self):
        if self.pid:
            try:
                os.kill(self.pid, signal.SIGINT)
                deadline=time.monotonic()+10
                while time.monotonic()<deadline:
                    self.pump()
                    if os.waitpid(self.pid, os.WNOHANG)[0]: break
                else:
                    os.kill(self.pid, signal.SIGKILL); os.waitpid(self.pid, 0)
            except (ProcessLookupError, ChildProcessError): pass
            self.pid=None
        if self.fd is not None: os.close(self.fd); self.fd=None

    def assert_mapper_stopped(self):
        pid=int((self.area/'mapper.pid').read_text())
        try: os.kill(pid, 0)
        except ProcessLookupError: return
        self.fail('Mapper still exists after cancellation')

    def test_q_immediately_cancels_then_menu_accepts_input(self):
        self.start('cancel')
        deadline=time.monotonic()+.6
        while time.monotonic()<deadline: self.pump(.05)
        # Inspect only the running frame after the full redraw.
        frame=bytes(self.data).rsplit(b'\x1b[2J',1)[-1].decode()
        self.assertNotIn('[1] Запустить',frame)
        self.assertNotIn('Действие: 1',frame)
        self.assertIn('[Q] Остановить',frame)
        self.assertIn('Прошло:',frame)
        self.assertNotIn('Индикатор показывает ожидание процесса',frame)
        frames=re.findall(r'\[([|/\\-]+)\] Прошло:',frame)
        self.assertEqual(set(frames),{'|','/','-','\\'})
        self.assertTrue(all(len(value)==1 for value in frames))
        os.write(self.fd,b'q')  # Deliberately no Enter.
        self.until('МЕНЮ СНОВА АКТИВНО')
        self.assertIn(b'RETURN_CODE=130',self.data)
        self.assertEqual((self.area/'result/status').read_text().strip(),'cancelled')
        self.assertTrue((self.area/'closed').exists())
        self.assert_mapper_stopped()
        os.write(self.fd,b'z\n');self.until('MENU_INPUT=z');self.wait_exit(0)

    def test_ctrl_c_exits_and_restores_screen(self):
        self.start('cancel')
        os.write(self.fd,b'\x03')  # Real terminal-generated SIGINT, not kill(pid).
        self.wait_exit(130)
        self.assert_mapper_stopped()
        self.assertTrue((self.area/'closed').exists())
        self.assertNotIn('МЕНЮ СНОВА АКТИВНО'.encode(),self.data)
        self.assertIn(b'\x1b[2J\x1b[H\x1b[?1049l',self.data)
        self.assertIn('NGSMe завершён по Ctrl+C.'.encode(),self.data)

    def test_normal_completion_cleans_up_and_returns_success(self):
        self.start('success')
        self.until('МЕНЮ СНОВА АКТИВНО')
        self.assertIn(b'RETURN_CODE=0',self.data)
        self.assert_mapper_stopped()
        os.write(self.fd,b'0\n');self.until('MENU_INPUT=0');self.wait_exit(0)

    def test_worker_failure_stops_animation_and_returns_error(self):
        self.start('error')
        self.until('МЕНЮ СНОВА АКТИВНО')
        self.assertIn(b'RETURN_CODE=7',self.data)
        self.assert_mapper_stopped()
        os.write(self.fd,b'0\n');self.until('MENU_INPUT=0');self.wait_exit(0)


if __name__ == '__main__': unittest.main()
