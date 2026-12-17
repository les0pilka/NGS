"""Bash resume commands and Linux project locks in disposable installations."""
import os
from pathlib import Path
import shutil
import signal
import subprocess
import sys
import tempfile
import time
import unittest


ROOT = Path(__file__).resolve().parents[1]
DRIVER = r'''
source "$1"
shift
CURRENT_PROJECT=$TEST_PROJECT
monitor_start() { :; }
genome_call() {
    case "$1" in
        preview) printf 'Проверенный план\n' ;;
        length) echo 1 ;;
        lane)
            [[ $CONDA_BIN == '/conda old' && ${PREFIXES[1]} == '/qc old' &&
               ${PREFIXES[3]} == '/trim old' && $PYTHON_BIN == "$ANALYZER_PYTHON" ]] || return 21
            echo RESUMED ;;
        *) return 22 ;;
    esac
}
json_get() {
    case "$2" in
        resume_from) cat "$1" ;;
        trimmer) echo fastp ;;
        qc.resources.threads|qc.resources.memory_mb) echo 1 ;;
        conda) echo '/conda old' ;;
        tools.fastqc.prefix) echo '/qc old' ;;
        tools.fastp.prefix) echo '/trim old' ;;
        *) return 23 ;;
    esac
}
cycle_get() { [[ $1 == genome_root ]] && echo "$CURRENT_PROJECT/runs/new"; }
analyzer_python() {
    [[ -n $ANALYZER_PYTHON && $1 == -m ]] || return 24
    echo "$*" >> "$TEST_CALLS"
    local module=$2 op=$3 arg id= output=
    shift 3
    while (( $# )); do
        arg=$1; shift
        case "$arg" in
            --run-id|--resume-id) id=$1; shift ;;
            --output) output=$1; shift ;;
            --project) [[ $1 == "$CURRENT_PROJECT" ]] || return 25; shift ;;
        esac
    done
    case "$module/$op" in
        ngsme_history.resume/list)
            if [[ ${EMPTY:-} ]]; then echo 'Прерванных запусков нет.'
            else printf '1. attempt-A Прерван\n2. attempt-B Отменён\n'; fi ;;
        ngsme_history.resume/prepare)
            [[ $id != latest ]] || id=attempt-A
            printf '%s\n' "${OTHER_ID:-$id}" > "$output"
            printf 'Продолжение %s\n' "$id" ;;
        ngsme_history.bridge/session)
            [[ -n $id && -f $CURRENT_PROJECT/.ngsme.lock ]] || return 26
            if flock -n "$CURRENT_PROJECT" true; then return 27; fi
            [[ ! ${REJECT:-} ]] || { echo 'Исходный файл изменён' >&2; return 28; }
            mkdir -p "$CURRENT_PROJECT/runs/new" ;;
        ngsme_history.bridge/close|ngsme_history.pdf_report/*|ngsme_history.project_reports/*) ;;
        *) return 29 ;;
    esac
}
if [[ $1 == menu ]]; then
    FULLSCREEN=${FRAMED:-0}
    full_cycle_menu
else
    main --full-cycle --project "${CURRENT_PROJECT##*/}" "$@"
fi
'''
LOCK = r'''
source "$TEST_SCRIPT"
CURRENT_PROJECT=$TEST_PROJECT
project_lock_acquire || { echo "$MESSAGE"; exit 10; }
'''


@unittest.skipUnless(sys.platform.startswith('linux') and shutil.which('flock'), 'Linux flock required')
class ResumeUI(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory(prefix='ngsme continue ')
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.script = self.root/'ngsme.sh'
        shutil.copy(ROOT/'ngsme.sh', self.script)
        shutil.copytree(ROOT/'lib', self.root/'lib')
        self.project = self.root/'projects'/'Тест 1'
        self.project.mkdir(parents=True)
        self.marker = self.project/'.ngsme.lock'
        self.calls = self.root/'calls'
        self.calls.touch()
        mock = self.root/'mock'
        mock.write_text('''#!/usr/bin/env bash
[[ $1 == -I && $2 == -c ]] && exit 0
[[ $3 == ngsme_history.monitor_exec && $4 == orchestrator ]] || exit 30
echo finish >> "$TEST_CALLS"
''')
        mock.chmod(0o700)
        self.env = dict(os.environ, NGSME_HOME=str(self.root/'home'), TEST_CALLS=str(self.calls),
                        TEST_PROJECT=str(self.project), TEST_SCRIPT=str(self.script), TERM='dumb',
                        NGSME_ANALYZER_PYTHON=str(mock), TEST_PYTHON=sys.executable)
        for key in ('PROJECTS_DIR', 'PROJECTS_ROOT', 'NGSME_PROJECTS_DIR', 'PYTHONPATH'):
            self.env.pop(key, None)

    def shell(self, *args, answers='', code=DRIVER, **env):
        return subprocess.run(['bash', '-c', code, 'test', str(self.script), *args], cwd=self.root,
                              env=dict(self.env, **env), input=answers, text=True, capture_output=True, timeout=10)

    def test_list_does_not_start_session_or_change_project(self):
        p = self.shell('--list-resumable')
        self.assertEqual(p.returncode, 0, p.stderr)
        self.assertIn('attempt-B', p.stdout)
        self.assertEqual(list(self.project.iterdir()), [])
        self.assertNotIn('session', self.calls.read_text())

    def test_reject_conflicting_modes_before_preparation(self):
        for args in (('--resume', 'latest', '--config', 'file'), ('--config', 'file', '--resume', 'id'),
                     ('--list-resumable', '--resume', 'id'), ('--resume',), ('--resume', '')):
            with self.subTest(args=args):
                self.assertEqual(self.shell(*args).returncode, 2)
        self.assertFalse(self.calls.read_text())

    def test_latest_pins_preview_id_and_skips_complete_lane(self):
        p = self.shell('--resume', 'latest', '--report', 'brief')
        self.assertEqual(p.returncode, 0, p.stdout+p.stderr)
        self.assertIn('Дорожка 1 уже обработана', p.stdout)
        self.assertFalse((self.root/'RESUMED').exists())
        calls = self.calls.read_text()
        self.assertIn('--resume-id attempt-A', calls)
        self.assertIn('finish\n', calls)
        self.assertIn('--mode brief', calls)
        self.assertFalse(self.marker.exists())

    def test_interactive_choice_preview_and_cancel(self):
        for framed in ('0', '1'):
            p = self.shell('menu', answers='4\n2\n0\n', FRAMED=framed)
            self.assertEqual(p.returncode, 0, p.stdout+p.stderr)
            self.assertIn('[4] Продолжить прерванный полный цикл', p.stdout)
            self.assertIn('Продолжение attempt-B', p.stdout)
            self.assertIn('Проверенный план', p.stdout)
            self.assertNotIn('session', self.calls.read_text())
        p = self.shell('menu', answers='4\n2\n1\n\n')
        self.assertIn('--resume-id attempt-B', self.calls.read_text(), p.stdout+p.stderr)
        self.assertIn('finish\n', self.calls.read_text())

    def test_no_attempts_and_preparation_or_session_failure(self):
        self.assertIn('Прерванных запусков нет.', self.shell('menu', answers='4\n\n', EMPTY='1').stdout)
        self.assertNotEqual(self.shell('--resume', 'attempt-B', OTHER_ID='attempt-A').returncode, 0)
        self.assertNotIn('session', self.calls.read_text())
        rejected = self.shell('--resume', 'attempt-B', REJECT='1')
        self.assertNotEqual(rejected.returncode, 0)
        self.assertIn('Исходный файл изменён', rejected.stderr)
        self.assertNotIn('finish\n', self.calls.read_text())
        self.assertFalse(self.marker.exists())

    def test_legacy_and_unrecognised_markers_are_never_removed(self):
        self.marker.mkdir()
        self.assertEqual(self.shell(code=LOCK).returncode, 10)
        self.marker.rmdir()
        self.marker.write_text('foreign')
        self.assertEqual(self.shell(code=LOCK).returncode, 10)
        self.assertEqual(self.marker.read_text(), 'foreign')
        self.marker.unlink()
        self.marker.symlink_to(self.calls)
        self.assertEqual(self.shell(code=LOCK).returncode, 10)
        self.assertTrue(self.marker.is_symlink())

    def test_normal_release_preserves_replaced_marker(self):
        p = self.shell(code=LOCK + '''
mv "$PROJECT_LOCK" "$PROJECT_LOCK.original"
cp "$PROJECT_LOCK.original" "$PROJECT_LOCK"
release_resources
''')
        self.assertEqual(p.returncode, 0, p.stderr)
        self.assertTrue(self.marker.is_file())

    def test_early_cleanup_keeps_both_lock_protocols_until_the_child_exits(self):
        p = self.shell(code=LOCK + '''
mkfifo "$TEST_PROJECT/gate"
cat "$TEST_PROJECT/gate" >/dev/null &
worker=$!
release_resources
rc=0
if mkdir -- "$PROJECT_LOCK" 2>/dev/null || flock -n "$TEST_PROJECT" true; then rc=1; fi
echo done > "$TEST_PROJECT/gate"
wait "$worker"
project_lock_acquire || exit 11
release_resources
exit "$rc"
''')
        self.assertEqual(p.returncode, 0, p.stderr)
        self.assertFalse(self.marker.exists())

    def test_sigkill_preserves_child_lock_until_the_last_writer_exits(self):
        shutil.copytree(ROOT/'ngsme_history', self.root/'ngsme_history', ignore=shutil.ignore_patterns('__pycache__'))
        (self.root/'writer.py').write_text('''
from pathlib import Path
import time
Path("writing").touch()
for _ in range(500):
    if Path("finish").exists(): break
    time.sleep(.02)
Path("done").touch()
''')
        code = LOCK + '''
setsid "$TEST_PYTHON" -B -m ngsme_history.monitor_exec orchestrator "$TEST_PYTHON" writer.py &
echo "$!" > wrapper
wait "$!"
'''
        p = subprocess.Popen(['bash', '-c', code], env=self.env, cwd=self.root,
                             stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        try:
            for _ in range(200):
                if (self.root/'writing').exists() or p.poll() is not None:
                    break
                time.sleep(.02)
            self.assertTrue((self.root/'writing').exists())
            self.assertEqual(self.shell(code=LOCK).returncode, 10)
            p.kill()
            p.wait(timeout=3)
            self.assertEqual(self.shell(code=LOCK).returncode, 10)
            os.kill(int((self.root/'wrapper').read_text()), signal.SIGKILL)
            self.assertEqual(self.shell(code=LOCK).returncode, 10)
        finally:
            (self.root/'finish').touch()
            p.communicate(timeout=5)
        self.assertTrue((self.root/'done').exists())
        self.assertTrue(self.marker.is_file())
        self.assertEqual(self.shell(code=LOCK + 'release_resources').returncode, 0)
        self.assertFalse(self.marker.exists())


if __name__ == '__main__':
    unittest.main()
