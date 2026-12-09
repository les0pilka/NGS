#!/usr/bin/env bash
# Real Bash/process lifecycle tests, including the fullscreen animation.
set -uo pipefail
ROOT=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd -P)

if [[ ${1:-} == worker ]]; then
    source "${NGSME_WAIT_SCRIPT:-$ROOT/ngsme.sh}"
    scenario=$2
    test_dir=$3
    LOG_FILE="$test_dir/$scenario.log"
    : > "$LOG_FILE"
    APP_HOME="$test_dir/app-$scenario"
    FULLSCREEN=1
    case "$scenario" in
        resistant_spinner)
            trap cleanup EXIT
            LOCK_DIR="$test_dir/parent-lock"; mkdir "$LOCK_DIR"; LOCK_HELD=1
            spinner() {
                trap '' TERM
                : > "$test_dir/spinner-ready"
                while :; do sleep 0.05; done
            }
            quick_task() {
                local tries
                saved_pid=$SPINNER_PID
                for ((tries=0; tries<100; tries++)); do
                    [[ ! -f $test_dir/spinner-ready ]] || return 42
                    sleep 0.01
                done
                return 43
            }
            run_task 'быстрая ошибка' quick_task
            rc=$?
            [[ $rc == 42 && -z $SPINNER_PID && -d $LOCK_DIR ]] || exit 10
            kill -0 "$saved_pid" 2>/dev/null && exit 11
            ;;
        empty_search)
            for ((attempt=0; attempt<40; attempt++)); do
                run_task 'поиск отсутствующего анализатора' find_tool 4
                [[ $? == 1 && -z $SPINNER_PID ]] || exit 12
            done
            grep -Fq 'Поиск завершён' "$LOG_FILE" || exit 13
            ;;
        blocked_python)
            prefix="$APP_HOME/envs/ngsme-fastqc-analyzer"
            mkdir -p "$prefix/bin" "$prefix/conda-meta"
            : > "$prefix/conda-meta/history"
            printf '#!/usr/bin/env bash\nexec sleep 30\n' > "$prefix/bin/python"
            chmod +x "$prefix/bin/python"
            NGSME_ANALYZER_PROBE_TIMEOUT=1
            run_task 'проверка зависшего Python' check_tool fastqc-analyzer "$prefix"
            [[ $? == 124 && -z $SPINNER_PID ]] || exit 14
            grep -Fq 'Остановка:' "$LOG_FILE" || exit 15
            ;;
        blocked_conda|blocked_pip)
            # A local stand-in blocks the installation phase under test.
            mkdir -p "$APP_HOME/envs" "$test_dir/bin"
            NGSME_ANALYZER_WHEEL="$test_dir/local.whl"
            printf 'fixture\n' > "$NGSME_ANALYZER_WHEEL"
            CONDA_BIN="$test_dir/bin/conda"
            prefix="$APP_HOME/envs/ngsme-fastqc-analyzer"
            NGSME_ANALYZER_INSTALL_TIMEOUT=1 NGSME_ANALYZER_PIP_TIMEOUT=1
            if [[ $scenario == blocked_conda ]]; then
                printf '#!/usr/bin/env bash\nexec sleep 30\n' > "$CONDA_BIN"
            else
                printf '#!/usr/bin/env bash\nexit 0\n' > "$CONDA_BIN"
                mkdir -p "$prefix/bin" "$prefix/conda-meta"
                : > "$prefix/conda-meta/history"
                : > "$prefix.ngsme-owner"
                printf '#!/usr/bin/env bash\nexec sleep 30\n' > "$prefix/bin/python"
                chmod +x "$prefix/bin/python"
            fi
            chmod +x "$CONDA_BIN"
            run_task 'установка анализатора' install_tool 4
            [[ $? == 1 && -z $SPINNER_PID ]] || exit 16
            grep -Fq 'Остановка:' "$LOG_FILE" || exit 17
            [[ -f $NGSME_ANALYZER_WHEEL ]] || exit 18
            ;;
        *) exit 99 ;;
    esac
    exit 0
fi

mkdir -p "$ROOT/tests/.tmp"
test_dir=$(mktemp -d "$ROOT/tests/.tmp/wait-tests.XXXXXX") || exit 1
# Keep this tiny fixture directory on failure, to aid diagnosis.
for scenario in resistant_spinner empty_search blocked_python blocked_conda blocked_pip; do
    timeout --kill-after=1s 8s bash "$0" worker "$scenario" "$test_dir" > "$test_dir/$scenario.output" 2>&1
    rc=$?
    if (( rc )); then
        printf 'FAIL: %s (code %s), logs: %s\n' "$scenario" "$rc" "$test_dir" >&2
        exit 1
    fi
    printf 'PASS: %s\n' "$scenario"
done
printf 'All 5 bounded-wait checks passed; logs: %s\n' "$test_dir"
