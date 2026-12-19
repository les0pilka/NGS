#!/usr/bin/env bash
# NGSMe — Bash orchestration, independent analysis and project history.
# Run with Bash, not sh. No environment activation or sudo is required.

if (( BASH_VERSINFO[0] < 4 )); then
    printf 'NGSMe: требуется Bash 4 или новее.\n' >&2
    exit 1
fi
set -o pipefail
umask 077

VERSION=0.6.9
MAPME_VERSION=0.2.19
# Resolve the real entry file once, including PATH and symlink invocation.
NGSME_ENTRY=${BASH_SOURCE[0]}
[[ -f $NGSME_ENTRY ]] || NGSME_ENTRY=$(type -P -- "$NGSME_ENTRY")
NGSME_ENTRY=$(readlink -f -- "$NGSME_ENTRY") || { printf 'Не удалось определить корень NGSMe.\n' >&2; return 2 2>/dev/null || exit 2; }
NGSME_ROOT=$(dirname -- "$NGSME_ENTRY")
INVOCATION_DIR=$(pwd -P)
ROOT_ERROR=
for configured_root in "${PROJECTS_ROOT:-}" "${PROJECTS_DIR:-}" "${NGSME_PROJECTS_DIR:-}"; do
    if [[ -n $configured_root && $(realpath -m -- "$configured_root") != "$NGSME_ROOT/projects" ]]; then
        ROOT_ERROR='Настройка каталога проектов конфликтует с корнем установки. Удалите PROJECTS_ROOT/PROJECTS_DIR/NGSME_PROJECTS_DIR из окружения.'
    fi
done
unset configured_root
PROJECTS_DIR="$NGSME_ROOT/projects"
PROJECTS_ROOT=$PROJECTS_DIR
readonly NGSME_ROOT PROJECTS_DIR PROJECTS_ROOT INVOCATION_DIR
PACKAGES=(sra-tools fastqc trimmomatic fastp fastqc-analyzer trim-galore cutadapt bbmap sickle-trim graphmap gem3-mapper dragmap hisat-3n nextgenmap minimap2 seqmap bwa hisat2 samtools)
NAMES=('SRA Toolkit' 'FastQC' 'Trimmomatic' 'fastp' 'Python + FastQC Analyzer' 'Trim Galore' 'Cutadapt' 'BBDuk (BBMap)' 'sickle-trim' 'GraphMap / GraphMap2' 'GEM3' 'DRAGMAP' 'HISAT-3N' 'NextGenMap' 'minimap2' 'SeqMap' 'BWA aln' 'HISAT2' 'SAMtools')
CALLER_OFFSET=${#PACKAGES[@]}
PACKAGES+=(freebayes nvc speedseq deepvariant varscan bcftools vardict-java clair3 strelka platypus-variant octopus)
NAMES+=('FreeBayes' 'Naive Variant Caller (NVC)' 'SpeedSeq var' 'DeepVariant' 'VarScan 2' 'BCFtools mpileup + call' 'VarDict (Java)' 'Clair3' 'Strelka2' 'Platypus' 'Octopus')
CALLER_COUNT=$(("${#PACKAGES[@]}"-CALLER_OFFSET))
PACKAGES+=(qualimap picard gatk4 multiqc mapme)
NAMES+=('Qualimap BAM QC' 'Picard MarkDuplicates' 'GATK BaseRecalibrator + ApplyBQSR' 'MultiQC' "MapMe $MAPME_VERSION")
STATES=() PREFIXES=()
for i in "${!PACKAGES[@]}"; do STATES[i]='Ожидание'; PREFIXES[i]=; done
unset i
ENVIRONMENTS=()
CONDA_BIN= PYTHON_BIN= APP_HOME= LOG_FILE= WORK_DIR=
SPINNER_PID= LOCK_DIR= LOCK_HELD=0 FULLSCREEN=0 SCREEN_ACTIVE=0
WIDTH=78 HEIGHT=24 MESSAGE= LAST_LOG=
WINDOW_STTY=
CURRENT_PROJECT= PROJECT_LOCK= PROJECT_LOCK_HELD=0 INPUT=
SRA_DIRECTORY=
RECOVERY_STAGE= RECOVERY_READS=
PROJECT_LIST=() FASTQ_FILES=()
TARGET_MODE=default
TARGET_FILES=() BROWSER_ENTRIES=() READ_CATALOG=()
TRIM_R1=() TRIM_R2=()
FASTQC_REPORTS=()
FASTQC_INPUTS=()
ANALYZER_PYTHON= ANALYZER_PREFIX=
LAST_TRIM_OUTPUT= LAST_TRIM_REPORTS= LAST_TRIM_STAGE=
# A rebuilt wheel can keep both the NGSMe and MapMe version numbers.
ANALYZER_PROBE='import sys, importlib.metadata as m, fastqc_analyzer as a
import fastqc_analyzer.quality, fastqc_analyzer.explain, ngsme_history.bridge, ngsme_history.mapping
import ngsme_history.seqmap_mapq, ngsme_history.seqmap_indel, ngsme_history.calling, ngsme_history.genome_cycle
import ngsme_history.pdf_report, ngsme_history.course_docx, ngsme_history.mapme_adapter, docx, reportlab
version, mapper = sys.argv[1:]
if (sys.version_info < (3,9) or m.version("fastqc-analyzer") != "0.1.0"
        or a.__build__ != "ngsme-" + version or ngsme_history.NGSME_VERSION != version):
    sys.exit(f"Требуется Python 3.9+ и wheel анализатора для NGSMe {version}.")
installed = ngsme_history.mapme_adapter.VERSION
if installed != mapper:
    sys.exit(f"В wheel NGSMe {version} найден адаптер MapMe {installed}. Требуется MapMe {mapper}.")
import ngsme_history.resource_manager
import ngsme_history.resume, ngsme_history.qc_resume
for name in ("memory_decision", "java_policy"):
    if not callable(getattr(ngsme_history.resource_manager, name, None)):
        sys.exit(f"В wheel NGSMe {version} отсутствует функция resource_manager.{name}.")'
HISTORY_CONTEXT=

stop_spinner() {
    local pid=$SPINNER_PID
    SPINNER_PID=
    if [[ -n $pid ]]; then
        # Only this disposable animation child is killed, never the foreground
        # task. TERM can be ignored or arrive during background shell startup.
        # The helper owns no files or application locks requiring cleanup.
        kill -KILL "$pid" 2>/dev/null || :
        wait "$pid" 2>/dev/null || :
    fi
}

release_resources() {
    # Only remove known temporary files; never remove conda environments.
    if [[ -n $WORK_DIR ]]; then
        rm -f -- "$WORK_DIR/envs.json" "$WORK_DIR/prefixes" "$WORK_DIR/tools.tsv"
        rmdir -- "$WORK_DIR" 2>/dev/null || :
        WORK_DIR=
    fi
    if (( LOCK_HELD )); then
        rmdir -- "$LOCK_DIR" 2>/dev/null || :
        LOCK_HELD=0
    fi
    if (( PROJECT_LOCK_HELD )); then
        project_lock_release
    fi
}

cleanup() {
    local exit_code=$?
    if [[ -n ${CYCLE_SCREEN_FD:-} ]]; then
        cycle_screen_stop
        exec >&"$CYCLE_SCREEN_FD" 2>&1
    fi
    stop_spinner
    release_resources
    if (( SCREEN_ACTIVE )); then
        if [[ -n $WINDOW_STTY ]]; then stty "$WINDOW_STTY" <&1 2>/dev/null || :; fi
        printf '\033[0m\033[?25h\033[2J\033[H\033[?1049l'
        SCREEN_ACTIVE=0
        if (( exit_code == 130 )); then printf 'NGSMe завершён по Ctrl+C.\n';
        else printf 'NGSMe завершён (код %s).\n' "$exit_code"; fi
    fi
    if [[ -n $LAST_LOG ]]; then
        printf 'Журнал NGSMe: %s\n' "$LAST_LOG"
    fi
}

init_screen() {
    if [[ -t 0 && -t 1 && ${TERM:-dumb} != dumb ]]; then
        FULLSCREEN=1
        SCREEN_ACTIVE=1
        WINDOW_STTY=$(stty -g 2>/dev/null) && stty -echo
        printf '\033[?1049h\033[?25l'
    fi
}

compact_window() {
    local rows=$1 cols=$2 message=$3 bar row
    printf '\033[2J\033[H\033[?25l'
    if (( cols >= 6 && rows >= 3 )); then
        printf -v bar '%*s' "$((cols-4))" ''; bar=${bar// /-}
        printf '+%s+\033[%d;1H+%s+' "$bar" "$rows" "$bar"
        for ((row=2;row<rows;row++)); do printf '\033[%d;1H|\033[%d;%dH|' "$row" "$row" "$((cols-2))"; done
        printf '\033[2;2H%s' "${message:0:cols-4}"
    fi
}

fit_window() {
    local cols rows key old_size=
    while :; do
        read -r rows cols < <(stty size 2>/dev/null) || return 0
        # PTYs without a reported size use the default 80×24 layout.
        (( cols && rows )) || return 0
        if (( cols >= 60 && rows >= 24 )); then
            WIDTH=$((cols-2)); (( WIDTH <= 100 )) || WIDTH=100
            HEIGHT=$rows
            return 0
        fi
        if [[ $old_size != "$rows-$cols" ]]; then
            old_size="$rows-$cols"
            compact_window "$rows" "$cols" 'NGSMe · увеличьте окно до 60×24 · Q — выход'
        fi
        if IFS= read -rsn1 -t 0.3 key && [[ ${key,,} == q ]]; then exit 0; fi
    done
}

# Bash counts characters. Paths can contain double-width or combining characters.
window_cells() {
    case "$1" in
        *[!$'\x20'-$'\x7e'$'\u0400'-$'\u052f']*) CELLS=$(wc -L <<< "$1") ;;
        *) CELLS=${#1} ;;
    esac
}

window_prefix() {
    local value=$1 width=$2 lo=0 hi=${#1} mid
    window_cells "$value"
    if (( CELLS <= width )); then PIECE=$value; return; fi
    (( hi <= width*2 )) || hi=$((width*2))
    while (( lo < hi )); do
        mid=$(((lo+hi+1)/2))
        window_cells "${value:0:mid}"
        if (( CELLS <= width )); then lo=$mid; else hi=$((mid-1)); fi
    done
    PIECE=${value:0:lo}
    window_cells "$PIECE"
}

# Break display text at terminal cells, retaining the complete path across rows.
window_wrap() {
    local text CELLS PIECE
    WINDOW_ROWS=()
    for text in "$@"; do
        text=${text//[[:cntrl:]]/ }
        if (( ! FULLSCREEN )); then WINDOW_ROWS+=("$text"); continue; fi
        while :; do
            window_prefix "$text" "$((WIDTH-4))"
            WINDOW_ROWS+=("$PIECE")
            (( ${#PIECE} < ${#text} )) || break
            text=${text:${#PIECE}}
        done
    done
}

# A completed operation can wait for another page if even the path alone is
# taller than the body. Callers can continue rendering at WINDOW_NEXT_ROW.
window_paragraphs() {
    local first=$1 last=$2 text i
    local -a WINDOW_ROWS
    shift 2
    window_wrap "$@"
    WINDOW_NEXT_ROW=$first
    for text in "${WINDOW_ROWS[@]}"; do
        if (( FULLSCREEN && WINDOW_NEXT_ROW > last )); then
            line "$((HEIGHT-1))" 'Нажмите клавишу для просмотра продолжения…'
            wait_key
            for ((i=first;i<=last;i++)); do line "$i" ''; done
            line "$((HEIGHT-1))" ''
            WINDOW_NEXT_ROW=$first
        fi
        line "$WINDOW_NEXT_ROW" "$text"
        WINDOW_NEXT_ROW=$((WINDOW_NEXT_ROW+1))
    done
}

line() {
    local row=$1 text=$2 capacity=$((WIDTH - 4)) CELLS PIECE
    if (( FULLSCREEN )); then
        text=${text//[[:cntrl:]]/ }
        window_cells "$text"
        if (( CELLS > capacity )); then
            window_prefix "$text" "$((capacity-3))"
            text="$PIECE..."; ((CELLS+=3))
        fi
        printf '\033[%s;3H%s%*s' "$row" "$text" "$((capacity-CELLS))" ''
    else
        printf '  %s\n' "$text"
    fi
}

rule() {
    local row=$1 bar
    printf -v bar '%*s' "$((WIDTH - 2))" ''
    bar=${bar// /-}
    if (( FULLSCREEN )); then
        printf '\033[%s;1H+%s+' "$row" "$bar"
    else
        printf '+%s+\n' "$bar"
    fi
}

draw_window() {
    local row
    if (( FULLSCREEN )); then
        if (( SCREEN_ACTIVE )) && [[ -t 0 && -t 1 ]]; then fit_window; fi
        printf '\033[2J\033[H\033[?25l'
        for ((row=2; row<HEIGHT; row++)); do
            printf '\033[%s;1H|\033[%s;%sH|' "$row" "$row" "$WIDTH"
        done
    fi
    rule 1
    line 2 "NGSMe  |  v${VERSION}"
    line 4 'NN   NN  GGGGG   SSSSS   MM   MM'
    line 5 'NNN  NN GG      SS       MMM MMM   eeeee'
    line 6 'NN N NN GG GGG   SSSSS   MM M MM  ee   ee'
    line 7 'NN  NNN GG   GG      SS  MM   MM  eeeeeee'
    line 8 'NN   NN  GGGGG   SSSSS   MM   MM   eeeee'
    rule 9
    rule "$((HEIGHT - 3))"
    rule "$HEIGHT"
}

show_menu() {
    draw_window
    line 11 'Подготовка к анализу NGS данных'
    line 13 'Проекты, загрузка исходных данных и контроль качества.'
    line 16 "$MESSAGE"
    line "$((HEIGHT - 6))" '[1] Установка софта'
    line "$((HEIGHT - 5))" '[2] Новый проект'
    line "$((HEIGHT - 4))" '[3] Мои проекты'
    line "$((HEIGHT - 2))" '[0] Выход'
    line "$((HEIGHT - 1))" 'Введите цифру и нажмите Enter: '
}

show_tools() {
    local i count=$((HEIGHT - 14)) start end
    start=$(( ${INSTALL_INDEX:-0} / count * count )); end=$((start + count))
    (( end <= ${#PACKAGES[@]} )) || end=${#PACKAGES[@]}
    line 10 "УСТАНОВКА СОФТА — $((start + 1))–$end из ${#PACKAGES[@]}"
    for ((i=start; i<end; i++)); do
        line "$((11 + i - start))" "${NAMES[i]}: ${STATES[i]}"
    done
    if (( FULLSCREEN )); then
        for ((i=end; i<start+count; i++)); do line "$((11+i-start))" ''; done
    fi
}

show_installation() {
    draw_window
    line 10 'УСТАНОВКА СОФТА'
    show_tools
    line "$((HEIGHT - 2))" 'Идёт подготовка программ. Ctrl+C — завершить NGSMe.'
}

progress() {
    line "${PROGRESS_ROW:-$((HEIGHT - 6))}" "$1"
}

spinner() {
    local label=$1 frame=0 elapsed start=$SECONDS
    local frames=('|' '/' '-' '\')
    # This disposable renderer must not keep a project locked after a crash.
    if (( PROJECT_LOCK_HELD )); then exec {PROJECT_LOCK_FD}<&-; fi
    while kill -0 "$$" 2>/dev/null; do
        elapsed=$((SECONDS - start))
        progress "[${frames[frame % 4]}] $label (${elapsed} с)"
        frame=$((frame + 1))
        sleep 0.12
    done
}

# The real command runs in the foreground. Its exit status, not the spinner,
# determines success. Ctrl+C reaches the command through the terminal normally.
run_task() {
    local label=$1 result
    shift
    printf '\n=== %s | %s ===\n' "$(date '+%F %T')" "$label" >> "$LOG_FILE"
    if (( FULLSCREEN )); then
        spinner "$label" &
        SPINNER_PID=$!
    else
        progress "[...] $label"
    fi
    "$@" >> "$LOG_FILE" 2>&1
    result=$?
    printf 'Команда завершена: %s; код %s.\n' "$label" "$result" >> "$LOG_FILE"
    stop_spinner
    if (( result == 0 )); then
        progress "[OK] $label"
    else
        progress "[!] $label — код ошибки: $result"
    fi
    return "$result"
}

select_conda() {
    local candidate=$1 directory
    [[ -f $candidate && -x $candidate ]] || return 1
    directory=$(cd -- "$(dirname -- "$candidate")" && pwd -P) || return 1
    CONDA_BIN="$directory/${candidate##*/}"
}

find_conda() {
    local candidate
    # Honour an explicit override, including a useful error for an invalid one.
    if [[ -n ${NGSME_CONDA_EXE:-} ]]; then
        select_conda "$NGSME_CONDA_EXE"
        return $?
    fi
    for candidate in "${CONDA_EXE:-}" "$(type -P conda 2>/dev/null)" \
        "$HOME/miniforge3/bin/conda" "$HOME/miniconda3/bin/conda" \
        "$HOME/anaconda3/bin/conda" "$HOME/mambaforge/bin/conda" \
        /opt/conda/bin/conda /opt/miniforge3/bin/conda /opt/miniconda3/bin/conda; do
        if [[ -n $candidate ]] && select_conda "$candidate"; then
            return 0
        fi
    done
    return 1
}

collect_environments() {
    local base candidate prefix
    base=$("$CONDA_BIN" info --base) || return 1
    [[ -d $base ]] || return 1
    PYTHON_BIN=
    for candidate in "$base/bin/python" "$(type -P python3 2>/dev/null)" \
        "$(type -P python 2>/dev/null)"; do
        if [[ -x $candidate ]] && "$candidate" -c \
            'import json, sys; sys.exit(sys.version_info.major < 3)' >/dev/null 2>&1; then
            PYTHON_BIN=$candidate
            break
        fi
    done
    if [[ -z $PYTHON_BIN ]]; then
        printf 'Не найден Python 3 для чтения списка окружений conda.\n'
        return 1
    fi
    "$CONDA_BIN" env list --json > "$WORK_DIR/envs.json" || return 1
    # JSON and NUL delimiters preserve spaces in environment prefixes.
    # Reject control characters because prefixes are also displayed and saved as TSV.
    "$PYTHON_BIN" - "$WORK_DIR/envs.json" "$base" <<'PY' > "$WORK_DIR/prefixes" || return 1
import json
import sys

with open(sys.argv[1], encoding="utf-8") as stream:
    prefixes = json.load(stream)["envs"]
if not isinstance(prefixes, list) or not all(isinstance(p, str) for p in prefixes):
    raise ValueError("Invalid conda environment list")
for prefix in dict.fromkeys([sys.argv[2]] + prefixes):
    if prefix and not any(ord(c) < 32 or ord(c) == 127 for c in prefix):
        sys.stdout.buffer.write(prefix.encode("utf-8") + b"\0")
PY
    ENVIRONMENTS=()
    while IFS= read -r -d '' prefix; do
        [[ -d $prefix/conda-meta ]] && ENVIRONMENTS+=("$prefix")
    done < "$WORK_DIR/prefixes"
    # Also inspect NGSMe's own environments if the conda registry lost an entry.
    for prefix in "$APP_HOME"/envs/*; do
        [[ -d $prefix/conda-meta ]] && ENVIRONMENTS+=("$prefix")
    done
    (( ${#ENVIRONMENTS[@]} > 0 ))
}

check_command() {
    local prefix=$1 command=$2
    shift 2
    local -a limits=() instrument=()
    [[ $command != bbduk.sh ]] || limits=(env '_JAVA_OPTIONS=-Xms16m -Xmx128m')
    # An inherited PATH must not make software from another environment count.
    [[ -x $prefix/bin/$command ]] || return 1
    [[ -z ${NGSME_MONITOR_DIR:-} ]] || instrument=("$ANALYZER_PYTHON" -I -m ngsme_history.monitor_exec version)
    "${instrument[@]}" timeout --kill-after=5s 60s "${limits[@]}" "$CONDA_BIN" run --no-capture-output \
        --prefix "$prefix" "$prefix/bin/$command" "$@"
}

analyzer_step() {
    local seconds=$1 label=$2 result
    shift 2
    if [[ ! $seconds =~ ^[1-9][0-9]{0,4}$ ]]; then
        printf 'Некорректный таймаут %s: %s (нужно целое число секунд 1–99999).\n' "$label" "$seconds" >&2
        return 2
    fi
    printf 'Начало: %s; ограничение %s с.\n' "$label" "$seconds"
    timeout --kill-after=5s "${seconds}s" "$@"
    result=$?
    if (( result == 124 || result == 137 )); then
        printf 'Остановка: %s; превышен лимит времени или процесс принудительно завершён (код %s).\n' "$label" "$result" >&2
    else
        printf 'Завершено: %s; код %s.\n' "$label" "$result"
    fi
    return "$result"
}

check_tool() {
    local package=$1 prefix=$2 answer rc=0
    case "$package" in
        sra-tools)
            check_command "$prefix" prefetch --version &&
                check_command "$prefix" fasterq-dump --version
            ;;
        fastqc) check_command "$prefix" fastqc --version ;;
        qualimap)
            answer=$(check_command "$prefix" qualimap --help) && [[ $answer == *bamqc* ]] &&
                printf '%s\n' "$answer" | awk '/QualiMap v/{print; found=1} END{exit !found}' ;;
        picard)
            answer=$(check_command "$prefix" picard MarkDuplicates --version 2>&1) || rc=$?
            # Picard 3 also exits 1 on a successful --version query.
            (( rc <= 1 )) && printf '%s\n' "$answer" | awk '/^Version:[ ]*[0-9]/{print; found=1} END{exit !found}' ;;
        gatk4) check_command "$prefix" gatk --version ;;
        multiqc) check_command "$prefix" multiqc --version ;;
        trimmomatic) check_command "$prefix" trimmomatic -version ;;
        fastp) check_command "$prefix" fastp --version ;;
        trim-galore) check_command "$prefix" trim_galore --version ;;
        cutadapt) check_command "$prefix" cutadapt --version ;;
        bbmap) check_command "$prefix" bbduk.sh --version ;;
        sickle-trim) check_command "$prefix" sickle --version ;;
        graphmap|gem3-mapper|dragmap|hisat-3n|nextgenmap|minimap2|seqmap|bwa|hisat2|samtools|mapme)
            check_mapping_tool "$package" "$prefix" ;;
        freebayes|nvc|speedseq|deepvariant|varscan|bcftools|vardict-java|clair3|strelka|platypus-variant|octopus)
            check_variant_tool "$package" "$prefix" ;;
        fastqc-analyzer)
            if [[ ! -x $prefix/bin/python || ! -f $prefix/conda-meta/history ]]; then
                printf 'Нет готового окружения с исполняемым Python: %s\n' "$prefix"
                return 1
            fi
            # This package uses only Python's standard library. Its own absolute
            # interpreter and -I are sufficient, without conda activation hooks.
            analyzer_step "${NGSME_ANALYZER_PROBE_TIMEOUT:-60}" "Python и импорт анализатора: $prefix" \
                "$prefix/bin/python" -I -c "$ANALYZER_PROBE" "$VERSION" "$MAPME_VERSION" ;;
        *) return 1 ;;
    esac
}

find_tool() {
    local i=$1 prefix
    if [[ ${PACKAGES[i]} == fastqc-analyzer ]]; then
        # The analyzer must live in its own NGSMe environment, including retries.
        for prefix in "$APP_HOME/envs/ngsme-fastqc-analyzer" "$APP_HOME/envs/ngsme-fastqc-analyzer-retry-"*; do
            # No matching retry glob: do not log a fictitious environment.
            [[ $prefix == "$APP_HOME/envs/ngsme-fastqc-analyzer" || -e $prefix || -L $prefix ]] || continue
            printf '\nПроверка Python + FastQC Analyzer в %s\n' "$prefix"
            if [[ ! -d $prefix || -L $prefix || ! -f $prefix.ngsme-owner ]]; then
                printf 'Пропуск: окружение отсутствует, является ссылкой или не принадлежит NGSMe.\n'
                continue
            fi
            if check_tool fastqc-analyzer "$prefix"; then PREFIXES[i]=$prefix; return 0; fi
        done
        printf 'Рабочее собственное окружение анализатора не найдено. Поиск завершён.\n'
        return 1
    fi
    if [[ ${PACKAGES[i]} == strelka && -f $APP_HOME/envs/ngsme-strelka.ngsme-owner ]] &&
        check_tool strelka "$APP_HOME/envs/ngsme-strelka"; then
        PREFIXES[i]="$APP_HOME/envs/ngsme-strelka"; return 0
    fi
    for prefix in "${ENVIRONMENTS[@]}"; do
        printf '\nПроверка %s в %s\n' "${NAMES[i]}" "$prefix"
        if check_tool "${PACKAGES[i]}" "$prefix"; then
            PREFIXES[i]=$prefix
            return 0
        fi
    done
    return 1
}

install_tool() {
    local i=$1 prefix="$APP_HOME/envs/ngsme-${PACKAGES[$1]}" mode=create
    local directory wheel=
    local -a extra=() packages=("${PACKAGES[$1]}")
    # 0.6.4's v0.6.5 binary failed exact-match controls; 0.5.2 is validated.
    [[ ${PACKAGES[i]} != graphmap ]] || packages=('graphmap=0.5.2')
    case "${PACKAGES[i]}" in
        mapme)
            if [[ $(uname -sm) != 'Linux x86_64' ]]; then
                printf 'В сборку входит MapMe для Linux x86_64. На этой платформе требуется готовое окружение с MapMe %s.\n' "$MAPME_VERSION"
                return 1
            fi
            (cd -- "$NGSME_ROOT/third_party/mapme" && sha256sum --check mapme.sha256) || return 1
            packages=(libsqlite libgomp libstdcxx) ;;
        samtools) packages=(samtools htslib) ;;
        octopus) if [[ $(uname -sm) == 'Linux x86_64' ]]; then packages=('octopus=0.7.4=h40a150c_0'); fi ;;
        speedseq) packages=(freebayes sambamba htslib parallel vawk curl) ;;
        deepvariant) packages=(apptainer) ;;
        strelka) if [[ $(uname -sm) == 'Linux x86_64' ]]; then packages=('strelka=2.9.10=h9ee0642_1')
                 else packages=('strelka=2.9.10'); fi ;;
    esac
    if [[ ${PACKAGES[i]} == fastqc-analyzer ]]; then
        directory=$NGSME_ROOT
        for wheel in "${NGSME_ANALYZER_WHEEL:-$directory/wheels/fastqc_analyzer-0.1.0-py3-none-any.whl}" \
                     "$directory/dist/fastqc_analyzer-0.1.0-py3-none-any.whl"; do
            [[ -s $wheel ]] && break
            [[ -z ${NGSME_ANALYZER_WHEEL:-} ]] || break
        done
        if [[ ! -s $wheel ]]; then printf 'Не найден wheel анализатора: %s\n' "$wheel"; return 1; fi
        packages=('python=3.11' pip 'reportlab>=4,<5' 'python-docx>=1.1,<2')
    fi
    if [[ -e $prefix || -L $prefix ]]; then
        # Only repair environments explicitly created by NGSMe.
        if [[ ! -f $prefix.ngsme-owner || -L $prefix ]]; then
            printf 'Окружение не принадлежит NGSMe, изменение пропущено: %s\n' "$prefix"
            return 1
        fi
        if [[ -f $prefix/conda-meta/history ]]; then
            mode=install
            extra=(--force-reinstall)
        else
            # Keep an interrupted creation intact and retry at a new prefix.
            prefix="${prefix}-retry-$(date '+%Y%m%d-%H%M%S')-$$"
        fi
    fi
    mkdir -p -- "$APP_HOME/envs" || return 1
    printf 'NGSMe %s\n' "$VERSION" > "$prefix.ngsme-owner" || return 1
    printf 'Целевое окружение: %s\n' "$prefix"
    if [[ ${PACKAGES[i]} == fastqc-analyzer ]]; then
        analyzer_step "${NGSME_ANALYZER_INSTALL_TIMEOUT:-900}" 'Conda: Python 3.11 и pip' \
            "$CONDA_BIN" "$mode" --yes --prefix "$prefix" \
            --override-channels --channel conda-forge --channel bioconda \
            --strict-channel-priority "${extra[@]}" "${packages[@]}" || return 1
        printf 'Установка FastQC Analyzer из %s\n' "$wheel"
        analyzer_step "${NGSME_ANALYZER_PIP_TIMEOUT:-120}" 'Pip: локальный wheel FastQC Analyzer' \
            "$prefix/bin/python" -I -m pip \
            install --no-index --no-deps --force-reinstall "$wheel" || return 1
    else
        "$CONDA_BIN" "$mode" --yes --prefix "$prefix" \
            --override-channels --channel conda-forge --channel bioconda \
            --strict-channel-priority "${extra[@]}" "${packages[@]}" || return 1
    fi
    case "${PACKAGES[i]}" in
        mapme) install_bundled_mapme "$prefix" || return 1 ;;
        speedseq) install_speedseq_var "$prefix" || return 1 ;;
        deepvariant) install_deepvariant_image "$prefix" || return 1 ;;
    esac
    printf '\nПроверка запуска после установки:\n'
    check_tool "${PACKAGES[i]}" "$prefix" || return 1
    PREFIXES[i]=$prefix
}

install_bundled_mapme() (
    local prefix=$1 stage
    mkdir -p -- "$prefix/bin" "$prefix/libexec" || return 1
    stage=$(mktemp -d -- "$prefix/.mapme.XXXXXX") || return 1
    trap 'rm -f -- "$stage/mapme" "$stage/mapme-launch"; rmdir -- "$stage"' EXIT
    install -m 755 -- "$NGSME_ROOT/third_party/mapme/mapme-linux-x86_64" "$stage/mapme" || return 1
    if [[ $(LD_LIBRARY_PATH="$prefix/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}" "$stage/mapme" --version) != "mapme $MAPME_VERSION" ]]; then
        printf 'Не удалось запустить MapMe %s. Для вложенного бинарника нужны Linux x86_64 и glibc 2.39 или новее.\n' "$MAPME_VERSION" >&2
        return 1
    fi
    install -m 755 -- "$NGSME_ROOT/third_party/mapme/mapme-launch" "$stage/mapme-launch" || return 1
    mv -fT -- "$stage/mapme" "$prefix/libexec/mapme-$MAPME_VERSION" || return 1
    mv -fT -- "$stage/mapme-launch" "$prefix/bin/mapme" || return 1
)

init_app_home() {
    local root=${NGSME_HOME:-${XDG_DATA_HOME:-$HOME/.local/share}/ngsme}
    [[ $root != *[$'\001'-$'\037'$'\177']* ]] || return 1
    mkdir -p -- "$root/logs" || return 1
    APP_HOME=$(cd -- "$root" && pwd -P) || return 1
}

prepare_storage() {
    init_app_home || return 1
    LOCK_DIR="$APP_HOME/.install.lock"
    if ! mkdir -- "$LOCK_DIR" 2>/dev/null; then
        MESSAGE="Подготовка уже запущена или осталась блокировка: $LOCK_DIR"
        return 1
    fi
    LOCK_HELD=1
    WORK_DIR=$(mktemp -d "$APP_HOME/.work.XXXXXX") || return 1
    LOG_FILE=$(mktemp "$APP_HOME/logs/install-$(date '+%Y%m%d-%H%M%S')-XXXXXX.log") || return 1
    LAST_LOG=$LOG_FILE
    printf 'NGSMe %s\n' "$VERSION" > "$LOG_FILE"
}

save_inventory() {
    local i
    printf 'package\tstatus\tprefix\n' > "$WORK_DIR/tools.tsv" || return 1
    for i in "${!PACKAGES[@]}"; do
        printf '%s\t%s\t%s\n' "${PACKAGES[i]}" "${STATES[i]}" "${PREFIXES[i]}" \
            >> "$WORK_DIR/tools.tsv" || return 1
    done
    mv -f -- "$WORK_DIR/tools.tsv" "$APP_HOME/tools.tsv"
}

install_software() {
    local i failures=0 INSTALL_INDEX=0 PROGRESS_ROW=$((HEIGHT - 2)) WINDOW_NEXT_ROW
    STATES=() PREFIXES=()
    for i in "${!PACKAGES[@]}"; do STATES[i]='Ожидание'; PREFIXES[i]=; done
    MESSAGE=
    show_installation
    if ! prepare_storage; then
        MESSAGE=${MESSAGE:-'Не удалось создать каталог для журналов и окружений NGSMe.'}
    elif ! command -v timeout >/dev/null 2>&1; then
        MESSAGE='Не найдена команда timeout. Установите GNU coreutils.'
    elif ! find_conda; then
        MESSAGE='Conda не найдена. Установите Miniforge/Miniconda; см. README.md.'
        printf '%s\n' "$MESSAGE" >> "$LOG_FILE"
    elif ! run_task 'Чтение существующих окружений conda' collect_environments; then
        MESSAGE='Не удалось прочитать окружения conda. Подробности в журнале.'
    else
        for i in "${!PACKAGES[@]}"; do
            INSTALL_INDEX=$i
            STATES[i]='Поиск в окружениях conda...'
            show_tools
            if run_task "Поиск ${NAMES[i]}" find_tool "$i"; then
                STATES[i]='Найдена, запуск проверен'
            else
                STATES[i]='Установка в окружение NGSMe...'
                show_tools
                if run_task "Установка ${NAMES[i]}" install_tool "$i"; then
                    STATES[i]='Установлена, запуск проверен'
                else
                    STATES[i]='ОШИБКА — см. журнал'
                    failures=$((failures + 1))
                fi
            fi
            show_tools
        done
        if (( failures == 0 )); then
            MESSAGE="Готово: все ${#PACKAGES[@]} программ доступны и запускаются."
        else
            MESSAGE="Подготовка завершена. Программ с ошибками: $failures из ${#PACKAGES[@]}."
        fi
        if ! save_inventory; then
            MESSAGE="$MESSAGE Не удалось сохранить tools.tsv."
        fi
    fi
    if [[ -n $LOG_FILE ]]; then
        printf '\n%s\n' "$MESSAGE" >> "$LOG_FILE"
    fi
    draw_window
    line 10 'УСТАНОВКА СОФТА — результат'
    line 12 'Полные пути окружений сохранены в журнале и tools.tsv.'
    window_paragraphs 14 "$((HEIGHT-4))" "$MESSAGE" "Журнал: ${LOG_FILE:-не создан}"
    line "$((HEIGHT - 2))" 'Возврат в главное меню'
    line "$((HEIGHT - 1))" 'Нажмите любую клавишу для продолжения...'
    wait_key
    # Release resources after every visit, including failed preparation.
    release_resources
    LOG_FILE=
}

wait_key() {
    if [[ -t 0 ]]; then
        IFS= read -r -s -n 1 _ || :
    else
        IFS= read -r _ || :
    fi
}

read_input() {
    local prompt=$1 key visible room=$((WIDTH - 4)) label_cells CELLS PIECE
    if (( FULLSCREEN )); then
        # Keep terminal echo (including a pasted path and Enter) off the border.
        window_cells "$prompt"
        if (( CELLS > room-6 )); then
            window_prefix "$prompt" "$((room-10))"; prompt="$PIECE... "; ((CELLS+=4))
        fi
        label_cells=$CELLS
        room=$((room-label_cells-1))
        INPUT=
        while :; do
            visible=$INPUT
            if (( ${#visible} > room )); then visible=${visible: -room}; fi
            window_cells "$visible"
            while (( CELLS > room )); do visible=${visible:1}; window_cells "$visible"; done
            line "$((HEIGHT - 1))" "$prompt$visible"
            printf '\033[%s;%sH\033[?25h' "$((HEIGHT - 1))" "$((3+label_cells+CELLS))"
            if ! IFS= read -rsn1 key; then printf '\033[?25l'; return 1; fi
            case "$key" in
                '') break ;;
                $'\004') printf '\033[?25l'; return 1 ;;
                $'\177'|$'\b') INPUT=${INPUT%?} ;;
                $'\025') INPUT= ;;
                $'\e') # Discard cursor/function key sequences in these simple fields.
                    if IFS= read -rsn1 -t 0.04 key && [[ $key == '[' || $key == O ]]; then
                        while IFS= read -rsn1 -t 0.04 key && [[ $key != [@-~] ]]; do :; done
                    fi ;;
                $'\027') while [[ $INPUT == *" " ]]; do INPUT=${INPUT%?}; done; INPUT=${INPUT%"${INPUT##* }"} ;;
                [[:print:]]) INPUT+=$key ;;
            esac
        done
        printf '\033[?25l'
        return 0
    fi
    [[ ${2:-} == drawn ]] || line "$((HEIGHT - 1))" "$prompt"
    IFS= read -r INPUT
}

# Short status screens also work before Python and Conda have been located.
window_notice() {
    local title=$1 WINDOW_NEXT_ROW
    shift
    draw_window
    line 10 "$title"
    window_paragraphs 12 "$((HEIGHT-4))" "$@"
}

# The already prepared file stays intact. Navigation only moves the viewport.
window_document() {
    local title=$1 file=$2 actions=$3 accepted=$4 offset=0 slot row width=0 count
    local -a rows=() WINDOW_ROWS
    while :; do
        draw_window
        count=$((HEIGHT-15))
        if (( width != WIDTH-4 )); then
            width=$((WIDTH-4)); rows=(); offset=0
            while IFS= read -r row || [[ -n $row ]]; do
                window_wrap "$row"
                rows+=("${WINDOW_ROWS[@]}")
            done < "$file"
        fi
        offset=$((offset/count*count))
        line 10 "$title"
        for ((slot=0;slot<count;slot++)); do line "$((11+slot))" "${rows[offset+slot]:-}"; done
        if (( ${#rows[@]} > count )); then
            line "$((HEIGHT-4))" "Страница $((offset/count+1))/$(((${#rows[@]}+count-1)/count))    [<] Назад   [>] Далее"
        fi
        line "$((HEIGHT-2))" "$actions"
        read_input 'Действие: ' || return 1
        case "$INPUT" in
            '>') if (( offset+count < ${#rows[@]} )); then ((offset+=count)); fi ;;
            '<') if (( offset >= count )); then ((offset-=count)); fi ;;
            *) [[ $INPUT =~ $accepted ]] && return 0 ;;
        esac
    done
}

pause_screen() {
    line "$((HEIGHT - 1))" 'Нажмите любую клавишу для продолжения...'
    wait_key
}

valid_project_name() {
    # A name is one path component; spaces and non-Latin letters are supported.
    [[ -n $1 && ${#1} -le 80 && $1 != .* && $1 != -* &&
        $1 != */* && $1 != *\\* && $1 != ' '* && $1 != *' ' &&
        $1 != *[$'\001'-$'\037'$'\177']* ]]
}

check_project_root() {
    if [[ -n $ROOT_ERROR || -L $PROJECTS_ROOT ]]; then
        MESSAGE=${ROOT_ERROR:-'projects должен быть обычной папкой внутри установки NGSMe.'}; return 1
    fi
    [[ ! -e $PROJECTS_ROOT || -d $PROJECTS_ROOT ]] || { MESSAGE='projects не является каталогом.'; return 1; }
}

check_current_project() {
    check_project_root || return 1
    local resolved
    resolved=$(realpath -e -- "$CURRENT_PROJECT") || return 1
    [[ -d $resolved && ! -L $CURRENT_PROJECT && $resolved == "$PROJECTS_ROOT/"* && ${resolved%/*} == "$PROJECTS_ROOT" ]] || {
        MESSAGE='Проект должен находиться непосредственно в projects этой установки.'; return 1;
    }
}

ensure_project_dir() {
    local directory="$CURRENT_PROJECT/$1"
    [[ ! -L $directory ]] || return 1
    mkdir -p -- "$directory" && [[ -d $directory ]]
}

collect_fastq() {
    local file
    FASTQ_FILES=()
    for file in "$CURRENT_PROJECT/FastQ/"*; do
        if safe_read_path "$file" && is_fastq "$file"; then
            FASTQ_FILES+=("$file")
        fi
    done
}

is_fastq() {
    case "$1" in *.fastq|*.fq|*.fastq.gz|*.fq.gz) return 0 ;; esac
    return 1
}

safe_read_path() {
    local path=$1 relative component parent="$CURRENT_PROJECT/FastQ"
    [[ $path == "$parent/"* && -f $path && ! -L $parent &&
        $path != *[$'\001'-$'\037'$'\177']* ]] || return 1
    relative=${path#"$parent/"}
    while [[ -n $relative ]]; do
        component=${relative%%/*}
        [[ -n $component && $component != .* ]] || return 1
        parent+="/$component"
        [[ ! -L $parent ]] || return 1
        [[ $relative == */* ]] || break
        relative=${relative#*/}
    done
}

collect_targets() {
    local file
    if [[ $TARGET_MODE == default ]]; then
        collect_fastq
    else
        FASTQ_FILES=()
        for file in "${TARGET_FILES[@]}"; do
            if ! safe_read_path "$file" || ! is_fastq "$file"; then
                MESSAGE='Целевой файл недоступен. Обновите выбор файлов.'
                return 1
            fi
            FASTQ_FILES+=("$file")
        done
    fi
    if (( ${#FASTQ_FILES[@]} == 0 )); then
        MESSAGE='В FastQ нет данных или выбор пуст. Выберите целевые файлы.'
        return 1
    fi
}

walk_fastq() {
    local path
    # A snapshot: hidden staging directories and symlinks are never traversed.
    for path in "$1/"*; do
        [[ -e $path && ! -L $path && $path != *[$'\001'-$'\037'$'\177']* ]] || continue
        if [[ -d $path ]]; then
            BROWSER_ENTRIES+=("$path/")
            walk_fastq "$path"
        elif is_fastq "$path"; then
            BROWSER_ENTRIES+=("$path")
            READ_CATALOG+=("$path")
        fi
    done
}

select_targets() {
    local page=0 size=$((HEIGHT - 18)) start end i entry file mark count total choice all
    local -A picked=()
    BROWSER_ENTRIES=() READ_CATALOG=()
    walk_fastq "$CURRENT_PROJECT/FastQ"
    collect_targets || :
    for file in "${FASTQ_FILES[@]}"; do picked["$file"]=1; done
    MESSAGE=
    while :; do
        draw_window
        start=$((page * size)); end=$((start + size))
        (( end > ${#BROWSER_ENTRIES[@]} )) && end=${#BROWSER_ENTRIES[@]}
        line 10 'ВЫБОР ЦЕЛЕВЫХ ФАЙЛОВ — номер переключает отметку'
        line 11 'Папка отмечает все FASTQ внутри, включая вложенные папки.'
        for ((i=start; i<end; i++)); do
            entry=${BROWSER_ENTRIES[i]}; count=0; total=0
            for file in "${READ_CATALOG[@]}"; do
                if [[ $file == "$entry" || ( $entry == */ && $file == "$entry"* ) ]]; then
                    total=$((total + 1))
                    [[ ${picked["$file"]:-} ]] && count=$((count + 1))
                fi
            done
            mark=' '
            (( count > 0 )) && mark='~'
            (( total > 0 && count == total )) && mark=x
            line "$((12 + i - start))" "[$((i + 1))] [$mark] ${entry#"$CURRENT_PROJECT/FastQ/"}"
        done
        line "$((HEIGHT - 6))" "Выбрано: ${#picked[@]}. Страница $((page + 1)). $MESSAGE"
        line "$((HEIGHT - 5))" '[0] Применить   [*] Все   [-] Очистить   [< >] Страницы'
        line "$((HEIGHT - 4))" '[d] По умолчанию (файлы в корне FastQ)   [x] Отмена'
        line "$((HEIGHT - 2))" 'Выбор действует для FastQC и триммирования в этом проекте.'
        read_input 'Номер или действие: ' || return 0
        choice=$INPUT; MESSAGE=
        case "$choice" in
            0)
                TARGET_FILES=()
                for file in "${READ_CATALOG[@]}"; do
                    [[ ${picked["$file"]:-} ]] && TARGET_FILES+=("$file")
                done
                TARGET_MODE=explicit
                MESSAGE="Целевых файлов: ${#TARGET_FILES[@]}."
                return 0 ;;
            '*') for file in "${READ_CATALOG[@]}"; do picked["$file"]=1; done; continue ;;
            '-') picked=(); continue ;;
            d|D) TARGET_MODE=default; TARGET_FILES=(); MESSAGE='Выбраны файлы в корне FastQ.'; return 0 ;;
            x|X) return 0 ;;
            '>') (( end < ${#BROWSER_ENTRIES[@]} )) && page=$((page + 1)); continue ;;
            '<') (( page > 0 )) && page=$((page - 1)); continue ;;
        esac
        if [[ $choice =~ ^[0-9]+$ && ${#choice} -le 9 ]]; then
            i=$((10#$choice - 1))
            if (( i >= 0 && i < ${#BROWSER_ENTRIES[@]} )); then
                entry=${BROWSER_ENTRIES[i]}; all=1
                for file in "${READ_CATALOG[@]}"; do
                    if [[ $file == "$entry" || ( $entry == */ && $file == "$entry"* ) ]]; then
                        [[ ${picked["$file"]:-} ]] || all=0
                    fi
                done
                for file in "${READ_CATALOG[@]}"; do
                    if [[ $file == "$entry" || ( $entry == */ && $file == "$entry"* ) ]]; then
                        if (( all )); then unset 'picked[$file]'; else picked["$file"]=1; fi
                    fi
                done
                continue
            fi
        fi
        MESSAGE='Нет такого номера.'
    done
}

new_project() {
    local name relative_path directory
    MESSAGE=
    check_project_root || return 0
    while :; do
        draw_window
        line 10 'НОВЫЙ ПРОЕКТ'
        line 12 'Имя проекта: до 80 символов; можно использовать пробелы.'
        line 13 'Без разделителей пути, начальной точки и пробелов по краям.'
        line 16 "$MESSAGE"
        line "$((HEIGHT - 2))" '[0] Отмена'
        read_input 'Имя проекта: ' || return 0
        name=$INPUT
        [[ $name == 0 ]] && return 0
        if ! valid_project_name "$name"; then
            MESSAGE='Некорректное имя проекта.'
            continue
        fi
        if [[ -L $PROJECTS_ROOT ]] || ! mkdir -p -- "$PROJECTS_ROOT"; then
            MESSAGE='Не удалось создать каталог projects (нужна обычная папка).'
            return 0
        fi
        if [[ -e $PROJECTS_ROOT/$name || -L $PROJECTS_ROOT/$name ]]; then
            MESSAGE='Такое имя уже занято. Выберите другое или откройте «Мои проекты».'
            continue
        fi
        if ! mkdir -- "$PROJECTS_ROOT/$name"; then
            MESSAGE='Не удалось создать проект. Проверьте права доступа.'
            return 0
        fi
        CURRENT_PROJECT="$PROJECTS_ROOT/$name"
        for directory in FastQ FASTA BAM; do
            if ! ensure_project_dir "$directory"; then
                rmdir -- "$CURRENT_PROJECT/FastQ" "$CURRENT_PROJECT/FASTA" "$CURRENT_PROJECT/BAM" "$CURRENT_PROJECT" 2>/dev/null || :
                MESSAGE="Не удалось создать папку $directory."
                return 0
            fi
        done
        draw_window
        line 10 "ПРОЕКТ СОЗДАН: $name"
        line 12 'Положите исходные FASTQ данные в эту директорию:'
        relative_path="$CURRENT_PROJECT/FastQ"
        line 13 "${relative_path:0:WIDTH-4}"
        line 14 "${relative_path:WIDTH-4}"
        line 15 'Поддерживаются .fastq, .fq, .fastq.gz и .fq.gz.'
        line 16 'Или загрузите данные по идентификатору SRA в меню проекта.'
        line 17 'Референсы для картирования положите в FASTA:'
        relative_path="$CURRENT_PROJECT/FASTA"
        line 18 "${relative_path:0:WIDTH-4}"
        line 19 "${relative_path:WIDTH-4}"
        line "$((HEIGHT - 2))" 'Далее откроется меню управления проектом.'
        pause_screen
        MESSAGE=
        project_menu
        return 0
    done
}

my_projects() {
    local directory page=0 page_size=$((HEIGHT - 14)) start end index choice
    MESSAGE=
    check_project_root || return 0
    while :; do
        PROJECT_LIST=()
        if [[ ! -L $PROJECTS_ROOT ]]; then
            for directory in "$PROJECTS_ROOT/"*; do
                [[ -d $directory && ! -L $directory ]] || continue
                [[ $directory != *[$'\001'-$'\037'$'\177']* ]] || continue
                PROJECT_LIST+=("$directory")
            done
        fi
        draw_window
        if (( ${#PROJECT_LIST[@]} == 0 )); then
            line 10 'МОИ ПРОЕКТЫ'
            line 12 'Проектов пока нет. Выберите «Новый проект» в главном меню.'
            pause_screen
            return 0
        fi
        (( page * page_size >= ${#PROJECT_LIST[@]} )) && page=0
        start=$((page * page_size))
        end=$((start + page_size))
        (( end > ${#PROJECT_LIST[@]} )) && end=${#PROJECT_LIST[@]}
        line 10 "МОИ ПРОЕКТЫ — $((start + 1))–$end из ${#PROJECT_LIST[@]}"
        for ((index=start; index<end; index++)); do
            line "$((11 + index - start))" "[$((index + 1))] ${PROJECT_LIST[index]##*/}"
        done
        line "$((HEIGHT - 2))" '[0] Главное меню    [>] Следующая страница    [<] Предыдущая'
        read_input 'Номер проекта: ' || return 0
        choice=$INPUT
        case "$choice" in
            0) MESSAGE=; return 0 ;;
            '>') (( end < ${#PROJECT_LIST[@]} )) && page=$((page + 1)); continue ;;
            '<') (( page > 0 )) && page=$((page - 1)); continue ;;
        esac
        if [[ $choice =~ ^[0-9]+$ && ${#choice} -le 9 ]]; then
            index=$((10#$choice - 1))
            if (( index >= 0 && index < ${#PROJECT_LIST[@]} )); then
                CURRENT_PROJECT=${PROJECT_LIST[index]}
                MESSAGE=
                project_menu
                continue
            fi
        fi
        line "$((HEIGHT - 2))" 'Нет такого номера проекта.'
        pause_screen
    done
}

show_project_menu() {
    draw_window
    local status=$MESSAGE
    collect_targets || :
    MESSAGE=$status
    line 10 "ПРОЕКТ: ${CURRENT_PROJECT##*/} | Целевых файлов: ${#FASTQ_FILES[@]}"
    line 11 "$MESSAGE"
    line "$((HEIGHT - 12))" '[1] Загрузить данные по идентификатору с помощью SRA Toolkit'
    line "$((HEIGHT - 11))" '[2] Оценка качества'
    line "$((HEIGHT - 10))" '[3] Триммирование'
    line "$((HEIGHT - 9))" '[4] Выбор целевых файлов'
    line "$((HEIGHT - 8))" '[5] FastQC Analyzer — готовые отчёты'
    line "$((HEIGHT - 7))" '[6] Полный цикл'
    line "$((HEIGHT - 6))" '[7] Сравнение результатов'
    line "$((HEIGHT - 5))" '[8] Картирование'
    line "$((HEIGHT - 4))" '[9] Variant Calling'
    line "$((HEIGHT - 2))" '[10] Курсовой отчёт (PDF и DOCX)     [0] Назад'
}

project_menu() {
    local choice
    check_current_project || return 0
    TARGET_MODE=default
    TARGET_FILES=()
    if [[ ! -d $CURRENT_PROJECT || -L $CURRENT_PROJECT ]] || ! ensure_project_dir FastQ; then
        MESSAGE='Проект недоступен или FastQ не является обычной папкой.'
        return 0
    fi
    while :; do
        show_project_menu
        read_input 'Выберите действие: ' || return 0
        choice=$INPUT
        case "$choice" in
            1) download_sra ;;
            2) quality_menu ;;
            3) trimming_menu ;;
            4) select_targets ;;
            5) analyze_existing_fastqc ;;
            6) full_cycle_menu ;;
            7) compare_menu ;;
            8) mapping_menu ;;
            9) variant_menu ;;
            10) project_report_menu ;;
            0) MESSAGE=; return 0 ;;
            '') MESSAGE= ;;
            *) MESSAGE='Выберите действие 1–10 или 0.' ;;
        esac
    done
}

start_project_operation() {
    local action=$1
    check_current_project || return 1
    LOG_FILE=
    MESSAGE=
    project_lock_acquire || return 1
    if ! ensure_project_dir logs || ! init_app_home; then
        MESSAGE='Не удалось подготовить каталоги для работы.'
        return 1
    fi
    WORK_DIR=$(mktemp -d "$APP_HOME/.work.XXXXXX") || return 1
    LOG_FILE=$(mktemp "$CURRENT_PROJECT/logs/$action-$(date '+%Y%m%d-%H%M%S')-XXXXXX.log") || return 1
    LAST_LOG=$LOG_FILE
    printf 'NGSMe %s\nПроект: %s\n' "$VERSION" "$CURRENT_PROJECT" > "$LOG_FILE"
    HISTORY_CONTEXT=
    if find_analyzer_python; then
        HISTORY_CONTEXT="$CURRENT_PROJECT/logs/.history-session-$(date '+%Y%m%d-%H%M%S')-$$.json"
        local -a session_args=()
        if [[ $action == full-cycle ]]; then
            session_args=(--plan "$CYCLE_DRAFT")
            [[ -z ${2:-} ]] || session_args+=(--resume-id "$2")
        fi
        [[ $action != variant-calling ]] || session_args=(--operation variant-calling)
        [[ $action != quality ]] || session_args=(--operation quality)
        if ! history_bridge session --project "$CURRENT_PROJECT" "${session_args[@]}" >> "$LOG_FILE" 2>&1; then
            MESSAGE='Не удалось открыть историю проекта. Зависимые действия остановлены; см. журнал.'
            if [[ $action == full-cycle && -n ${2:-} ]]; then
                local reason
                reason=$(tail -n 1 -- "$LOG_FILE")
                MESSAGE="Не удалось продолжить полный цикл. ${reason:-Подробности в журнале $LOG_FILE.}"
            fi
            HISTORY_CONTEXT=
            return 1
        fi
    else
        MESSAGE="Для истории проекта нужен Python с пакетом NGSMe $VERSION. Выполните «Установка софта»."
        return 1
    fi
}

finish_project_operation() {
    local first WINDOW_NEXT_ROW
    local -a WINDOW_ROWS
    if [[ -n $HISTORY_CONTEXT ]]; then
        if ! history_bridge close >> "$LOG_FILE" 2>&1; then
            MESSAGE="Ошибка сохранения истории; результаты сохранены локально. $MESSAGE"
        fi
        HISTORY_CONTEXT=
    fi
    [[ -n $MESSAGE ]] || MESSAGE='Операция не выполнена. Проверьте права и свободное место.'
    [[ -z $LOG_FILE ]] || printf '\n%s\n' "$MESSAGE" >> "$LOG_FILE"
    window_wrap "$MESSAGE" "Журнал: ${LOG_FILE:-не создан}"
    first=$((HEIGHT-3-${#WINDOW_ROWS[@]}))
    (( first >= 11 )) || first=11
    window_paragraphs "$first" "$((HEIGHT-4))" "$MESSAGE" "Журнал: ${LOG_FILE:-не создан}"
    line "$((HEIGHT - 2))" 'Возврат в меню проекта'
    release_resources
    pause_screen
    LOG_FILE=
}

resolve_project_tool() {
    local i=$1
    if ! command -v timeout >/dev/null 2>&1 || ! find_conda; then
        MESSAGE='Нужны conda и timeout. См. README и пункт «Установка софта».'
        return 1
    fi
    PREFIXES[i]=
    if ! run_task 'Чтение окружений conda' collect_environments; then
        MESSAGE='Не удалось прочитать окружения conda. См. журнал.'
        return 1
    fi
    if ! run_task "Поиск ${NAMES[i]}" find_tool "$i"; then
        MESSAGE="${NAMES[i]} недоступен. Откройте «Установка софта» в главном меню."
        return 1
    fi
}

run_project_tool() {
    local i=$1 command=$2 rc version task_log version_flag=--version
    shift 2
    [[ $command != trimmomatic ]] || version_flag=-version
    version=$(check_command "${PREFIXES[i]}" "$command" "$version_flag" 2>&1) || version=
    task_log=$(history_bridge tool-start --tool "$command" --version-string "$version" -- "${PREFIXES[i]}/bin/$command" "$@") || return 3
    LAST_TOOL_LOG=$task_log
    # Keep toolkit-generated auxiliary files inside the project as well.
    if [[ ${CYCLE_ACTIVE:-0} == 1 ]]; then
        local -a instrument=()
        [[ -z ${NGSME_MONITOR_DIR:-} ]] || instrument=("$ANALYZER_PYTHON" -I -m ngsme_history.monitor_exec tool)
        (cd -- "$CURRENT_PROJECT" && exec setsid "${instrument[@]}" env "_JAVA_OPTIONS=-Xms16m -Xmx${NGSME_MEMORY_MB:-1024}m" "$CONDA_BIN" run --no-capture-output \
            --prefix "${PREFIXES[i]}" "${PREFIXES[i]}/bin/$command" "$@") > "$task_log" 2>&1 &
        CYCLE_CHILD=$!
        wait "$CYCLE_CHILD"; rc=$?; CYCLE_CHILD=
    else
        (cd -- "$CURRENT_PROJECT" && "$CONDA_BIN" run --no-capture-output \
            --prefix "${PREFIXES[i]}" "${PREFIXES[i]}/bin/$command" "$@") > "$task_log" 2>&1
        rc=$?
    fi
    cat -- "$task_log"
    history_bridge tool-finish --exit-code "$rc" || return 3
    return "$rc"
}

history_bridge() {
    local operation=$1
    shift
    analyzer_python -m ngsme_history.bridge "$operation" --context "$HISTORY_CONTEXT" "$@"
}

sra_conflicts() {
    local accession=$1 file name
    for file in "$CURRENT_PROJECT/FastQ/$accession".* "$CURRENT_PROJECT/FastQ/${accession}_"*; do
        [[ -e $file || -L $file ]] || continue
        name=${file##*/}
        case "$name" in
            *.fastq|*.fq|*.fastq.gz|*.fq.gz) return 0 ;;
        esac
    done
    return 1
}

locate_sra_directory() {
    local accession=$1 directory file
    SRA_DIRECTORY=
    # Support both the normal layout and the extra accession directory left by 0.2.
    # Pass the containing accession directory to fasterq-dump, preserving dependencies.
    for directory in "$CURRENT_PROJECT/SRA/$accession" \
        "$CURRENT_PROJECT/SRA/$accession/$accession"; do
        [[ -d $directory && ! -L $directory ]] || continue
        for file in "$directory/$accession.sra" "$directory/$accession.sralite"; do
            if [[ -f $file && -r $file && -s $file && ! -L $file ]]; then
                SRA_DIRECTORY=$directory
                return 0
            fi
        done
    done
    return 1
}

prefetch_sra() {
    local accession=$1 directory file output_root="$CURRENT_PROJECT/SRA"
    for directory in "$output_root/$accession" "$output_root/$accession/$accession"; do
        if [[ -L $directory || -L $directory/$accession.sra || -L $directory/$accession.sralite ]]; then
            MESSAGE='Каталог или файл SRA является ссылкой; загрузка отменена.'
            printf '%s\n' "$MESSAGE"
            return 1
        fi
    done
    if locate_sra_directory "$accession"; then
        output_root=${SRA_DIRECTORY%/*}
        printf 'Найден локальный запуск: %s\n' "$SRA_DIRECTORY"
    elif [[ -d $output_root/$accession/$accession ]]; then
        # Resume an interrupted 0.2 download in its existing nested location.
        output_root="$output_root/$accession"
    fi
    printf 'Каталог загрузки prefetch: %s\n' "$output_root"
    # prefetch rechecks existing data and dependencies; nonzero size alone does not
    # establish that an interrupted download is complete, so do not skip this step.
    run_project_tool 0 prefetch "$accession" --output-directory "$output_root" --max-size u || return 1
    if ! locate_sra_directory "$accession"; then
        MESSAGE='prefetch завершился, но читаемый непустой файл SRA не найден.'
        printf '%s\nПроверены: %s/%s[.sra|.sralite] и %s/%s/%s[.sra|.sralite]\n' \
            "$MESSAGE" "$CURRENT_PROJECT/SRA/$accession" "$accession" \
            "$CURRENT_PROJECT/SRA/$accession" "$accession" "$accession"
        return 1
    fi
    printf 'Каталог для fasterq-dump: %s\n' "$SRA_DIRECTORY"
    for file in "$SRA_DIRECTORY/$accession.sra" "$SRA_DIRECTORY/$accession.sralite"; do
        [[ ! -f $file ]] || printf 'Файл данных: %s\n' "$file"
    done
    return 0
}

find_completed_conversion() {
    local accession=$1 log entry candidate expected converting
    RECOVERY_STAGE= RECOVERY_READS=
    # Read previous logs as data only. A positive "reads written" statistic is
    # emitted by fasterq-dump on success; full validation below checks that count.
    for log in "$CURRENT_PROJECT/logs/"sra-*.log; do
        [[ -f $log && $log != "$LOG_FILE" ]] || continue
        candidate= expected= converting=0
        while IFS= read -r entry || [[ -n $entry ]]; do
            case "$entry" in
                'Временный каталог: '*) candidate=${entry#Временный каталог: } ;;
                *"| Преобразование $accession в FASTQ ===") converting=1 ;;
                'fasterq-dump quit with error'*|'Ошибка преобразования.'*) expected=; converting=0 ;;
            esac
            if (( converting )) && [[ $entry =~ ^reads\ written[[:space:]]*:[[:space:]]*([0-9][0-9,]*)[[:space:]]*$ ]]; then
                expected=${BASH_REMATCH[1]//,/}
            fi
        done < "$log"
        if [[ -n $expected && $expected != 0 &&
              ${candidate%/*} == "$CURRENT_PROJECT/SRA" &&
              ${candidate##*/} == ".convert-$accession."* &&
              -d $candidate/fastq && ! -L $candidate && ! -L $candidate/fastq ]]; then
            RECOVERY_STAGE=$candidate
            RECOVERY_READS=$expected
        fi
    done
    [[ -n $RECOVERY_STAGE ]]
}

validate_conversion_fastq() {
    local expected=$1
    shift
    "$PYTHON_BIN" - "$expected" "$@" <<'PY'
import sys

def validate(path):
    count = 0
    with open(path, "rb") as stream:
        while True:
            header = stream.readline()
            if not header:
                break
            sequence = stream.readline()
            separator = stream.readline()
            quality = stream.readline()
            if not (header.startswith(b"@") and separator.startswith(b"+")
                    and all(line.endswith(b"\n") for line in (header, sequence, separator, quality))):
                raise ValueError(f"{path}: invalid FASTQ record {count + 1} (FASTA is not FASTQ)")
            sequence, quality = sequence.rstrip(b"\r\n"), quality.rstrip(b"\r\n")
            if not sequence or len(sequence) != len(quality):
                raise ValueError(f"{path}: sequence/quality length mismatch at record {count + 1}")
            count += 1
    if not count:
        raise ValueError(f"{path}: no FASTQ records")
    print(f"FASTQ verified: {path}; reads: {count}", flush=True)
    return count

try:
    total = sum(validate(path) for path in sys.argv[2:])
    expected = sys.argv[1]
    if expected and total != int(expected):
        raise ValueError(f"Read count mismatch: files contain {total}, fasterq-dump reported {expected}")
    print(f"Total validated reads: {total}", flush=True)
except (OSError, ValueError) as error:
    print(f"ERROR: {error}", file=sys.stderr)
    sys.exit(1)
PY
}

publish_conversion_fastq() {
    local rc
    if ! history_bridge publish-start -- "$1" "$2" "$3" >> "$LOG_FILE" 2>&1; then
        MESSAGE='Не удалось зарегистрировать проверку FASTQ. Временные файлы сохранены.'
        return 1
    fi
    publish_conversion_fastq_impl "$@"
    rc=$?
    if ! history_bridge publish-finish --exit-code "$rc" >> "$LOG_FILE" 2>&1; then
        MESSAGE="Ошибка регистрации публикации FASTQ. $MESSAGE"
        return 1
    fi
    return "$rc"
}

publish_conversion_fastq_impl() {
    local accession=$1 stage=$2 expected=${3:-} file name target count=0
    local -a outputs=() targets=()
    local -A seen=()
    printf '\nПроверка содержимого каталога: %s/fastq\n' "$stage" >> "$LOG_FILE"
    # SRA Toolkit 3.4.1 may truncate .fastq to .fas in a Unicode output path.
    # Accept only accession-matching names; validate every record before renaming.
    for file in "$stage/fastq/"*; do
        [[ -f $file && ! -L $file ]] || continue
        name=${file##*/}
        printf 'Выходной файл: %s\n' "$file" >> "$LOG_FILE"
        [[ -s $file ]] || continue
        if [[ ! $name =~ ^${accession}(_[0-9]+)?\.(fastq|fast|fas|fa|f)$ ]]; then
            MESSAGE='Неожиданное имя выходного файла. Данные сохранены; см. журнал.'
            return 1
        fi
        target="${name%.*}.fastq"
        if [[ ${seen["$target"]:-} || -e $CURRENT_PROJECT/FastQ/$target || -L $CURRENT_PROJECT/FastQ/$target ]]; then
            MESSAGE='Конфликт имён FASTQ. Существующие и временные файлы сохранены.'
            return 1
        fi
        seen["$target"]=1
        outputs+=("$file")
        targets+=("$CURRENT_PROJECT/FastQ/$target")
    done
    if (( ${#outputs[@]} == 0 )); then
        MESSAGE='Преобразование не создало непустых FASTQ. См. журнал.'
        return 1
    fi
    if ! run_task 'Проверка формата и числа записей FASTQ' validate_conversion_fastq "$expected" "${outputs[@]}"; then
        MESSAGE='Проверка FASTQ не пройдена. Исходные результаты сохранены; см. журнал.'
        return 1
    fi
    for ((count=0; count<${#outputs[@]}; count++)); do
        if ! mv -nT -- "${outputs[count]}" "${targets[count]}" || [[ -e ${outputs[count]} ]]; then
            MESSAGE='Ошибка переноса FASTQ. Неперенесённые файлы остались в SRA/.'
            return 1
        fi
        printf 'Сохранён: %s\n' "${targets[count]}" >> "$LOG_FILE"
    done
    MESSAGE="Готово: $accession, файлов FASTQ: $count."
    rmdir -- "$stage/fastq" "$stage/tmp" "$stage" 2>/dev/null || :
}

sra_batch() {
    local accession=$1 stage expected
    if sra_conflicts "$accession"; then MESSAGE="FASTQ для $accession уже есть. Перезапись данных запрещена."; return 1; fi
    ensure_project_dir SRA && ensure_project_dir FastQ || return 1
    resolve_project_tool 0 || return 1
    if find_completed_conversion "$accession"; then
        printf '\nВосстановление завершённого преобразования: %s\nОжидалось чтений: %s\n' "$RECOVERY_STAGE" "$RECOVERY_READS" >> "$LOG_FILE"
        publish_conversion_fastq "$accession" "$RECOVERY_STAGE" "$RECOVERY_READS"
        return $?
    fi
    run_task "Загрузка и проверка $accession: prefetch" prefetch_sra "$accession" || { MESSAGE=${MESSAGE:-'Ошибка загрузки SRA. Проверьте журнал для подробностей ошибки.'}; return 1; }
    stage=$(mktemp -d "$CURRENT_PROJECT/SRA/.convert-$accession.XXXXXX") || return 1
    mkdir -- "$stage/fastq" "$stage/tmp" || return 1
    printf '\nВременный каталог: %s\n' "$stage" >> "$LOG_FILE"
    run_task "Преобразование $accession в FASTQ" run_project_tool 0 fasterq-dump \
        "$SRA_DIRECTORY" --outdir "$stage/fastq" --temp "$stage/tmp" --threads "${NGSME_THREADS:-2}" || { MESSAGE='Ошибка преобразования. SRA и временные данные сохранены.'; return 1; }
    expected=$(awk '/^reads written[[:space:]]*:/ {gsub(/,/, "", $NF); n=$NF} END {print n}' "$LOG_FILE")
    publish_conversion_fastq "$accession" "$stage" "$expected"
}

download_sra() {
    local accession stage expected
    MESSAGE=
    while :; do
        draw_window
        line 10 "ЗАГРУЗКА SRA — ${CURRENT_PROJECT##*/}"
        line 12 'Введите один идентификатор запуска: SRR, ERR или DRR + цифры.'
        line 14 'Исходные SRA и временные файлы будут храниться в папке SRA/.'
        line 15 'После преобразования FASTQ появятся в папке FastQ/.'
        line 16 "$MESSAGE"
        line "$((HEIGHT - 2))" '[0] Назад'
        read_input 'Идентификатор: ' || return 0
        accession=${INPUT^^}
        [[ $accession == 0 ]] && return 0
        if [[ $accession =~ ^(SRR|ERR|DRR)[0-9]+$ && ${#accession} -le 32 ]]; then
            break
        fi
        MESSAGE='Нужен Run ID (например, SRR123456), а не ID проекта или образца.'
    done
    line "$((HEIGHT - 2))" 'Идёт загрузка и преобразование. Ctrl+C — завершить NGSMe.'
    if ! start_project_operation sra; then
        finish_project_operation
        return 0
    fi
    sra_batch "$accession" || :
    finish_project_operation
}

fastqc_stem() {
    local suffix
    REPORT_STEM=${1##*/}
    # Match FastQC OfflineRunner's suffix removal, including compound names.
    for suffix in gz bz2 txt fastq fq csfastq sam bam ubam; do
        REPORT_STEM=${REPORT_STEM%.$suffix}
    done
}

fastqc_batch() {
    local stage file stem index=0 failures=0 suffix ok
    local destination=${FASTQC_DESTINATION:-$CURRENT_PROJECT/FastQC}
    mkdir -p -- "$destination" || return 1
    local -A seen=()
    FASTQC_REPORTS=()
    FASTQC_INPUTS=()
    # sample.fq and sample.fastq would both produce sample_fastqc.html.
    for file in "${FASTQ_FILES[@]}"; do
        fastqc_stem "$file"
        stem=$REPORT_STEM
        if [[ ${seen["$stem"]:-} ]]; then
            MESSAGE="Совпадают имена отчётов: $stem. Переименуйте исходные файлы."
            return 1
        fi
        seen["$stem"]=1
    done
    stage=$(mktemp -d "$destination/.run-$(date '+%Y%m%d-%H%M%S')-XXXXXX") || return 1
    printf '\nВременный каталог отчётов: %s\n' "$stage" >> "$LOG_FILE"
    for file in "${FASTQ_FILES[@]}"; do
        index=$((index + 1))
        fastqc_stem "$file"
        stem=$REPORT_STEM
        ok=0
        line 14 "Файл $index из ${#FASTQ_FILES[@]}: ${file##*/}"
        printf '\nИсходный файл: %s\n' "$file" >> "$LOG_FILE"
        if [[ -r $file && -s $file ]] && run_task "FastQC: файл $index из ${#FASTQ_FILES[@]}" \
            run_project_tool 1 fastqc --outdir "$stage" --threads "${NGSME_THREADS:-1}" --format fastq "$file"; then
            if [[ -s $stage/${stem}_fastqc.html && -s $stage/${stem}_fastqc.zip ]]; then
                ok=1
                for suffix in html zip; do
                    if [[ -d $destination/${stem}_fastqc.$suffix ||
                          -L $destination/${stem}_fastqc.$suffix ]]; then
                        ok=0
                    fi
                done
                if (( ok )); then
                    for suffix in html zip; do
                        mv -fT -- "$stage/${stem}_fastqc.$suffix" \
                            "$destination/${stem}_fastqc.$suffix" || ok=0
                    done
                fi
            fi
        fi
        if (( ! ok )); then
            failures=$((failures + 1))
            printf 'ОШИБКА обработки или сохранения отчётов: %s\n' "$file" >> "$LOG_FILE"
        else
            FASTQC_REPORTS+=("$destination/${stem}_fastqc.zip")
            FASTQC_INPUTS+=("$file")
        fi
    done
    rmdir -- "$stage" 2>/dev/null || :
    if (( failures )); then
        MESSAGE="FastQC: успешно $((index - failures)) из $index; ошибок: $failures. См. журнал."
        return 1
    fi
    MESSAGE="FastQC завершён: файлов $index. Отчёты в FastQC/."
}

process_fastqc() {
    draw_window
    line 10 "FASTQC — ${CURRENT_PROJECT##*/}"
    line 12 "$CURRENT_PROJECT/FastQ"
    line "$((HEIGHT - 2))" 'Идёт контроль качества. Ctrl+C — завершить NGSMe.'
    if ! start_project_operation fastqc; then
        finish_project_operation
        return 0
    fi
    if ! collect_targets; then
        :
    elif ! ensure_project_dir FastQC; then
        MESSAGE='Не удалось создать обычную папку FastQC.'
    elif resolve_project_tool 1; then
        if fastqc_batch && [[ ${NGSME_ANALYZER_AUTO:-1} != 0 ]]; then
            analyze_fastqc_reports "${FASTQC_REPORTS[@]}"
        fi
    fi
    finish_project_operation
}

find_analyzer_python() {
    ANALYZER_PYTHON= ANALYZER_PREFIX=
    if [[ -n ${NGSME_ANALYZER_PYTHON:-} ]]; then
        if [[ -x $NGSME_ANALYZER_PYTHON ]] && analyzer_step "${NGSME_ANALYZER_PROBE_TIMEOUT:-60}" \
            'Явно заданный Python анализатора' "$NGSME_ANALYZER_PYTHON" -I -c "$ANALYZER_PROBE" "$VERSION" "$MAPME_VERSION" >> "$LOG_FILE" 2>&1; then
            ANALYZER_PYTHON=$NGSME_ANALYZER_PYTHON
            return 0
        fi
    else
        # The isolated analyzer can list interrupted runs even if the shell
        # no longer knows the path of the Conda saved in the original plan.
        if init_app_home && find_tool 4 >> "$LOG_FILE" 2>&1; then
            ANALYZER_PREFIX=${PREFIXES[4]}
            ANALYZER_PYTHON="$ANALYZER_PREFIX/bin/python"
            return 0
        fi
    fi
    MESSAGE="Для анализатора нужен Python 3.9+ и сборка $VERSION с адаптером MapMe $MAPME_VERSION. Выполните «Установка софта»."
    return 1
}

analyzer_python() {
    if (( FULLSCREEN )); then
        local -x NGSME_WINDOW_COLS=$WIDTH NGSME_WINDOW_ROWS=$HEIGHT NGSME_WINDOW_VERSION=$VERSION
    fi
    if [[ -n ${NGSME_MONITOR_DIR:-} ]]; then
        "$ANALYZER_PYTHON" -I -m ngsme_history.monitor_exec python "$ANALYZER_PYTHON" -I "$@"
    else
        "$ANALYZER_PYTHON" -I "$@"
    fi
}

run_fastqc_analyzer() {
    local text_output=$1 attempt_id rc output directory
    shift
    directory=${text_output%/*}; output="$directory/analysis.json"
    mkdir -p -- "$directory/logs" || return 1
    attempt_id=$(history_bridge get --field analysis_step_id) || return 3
    [[ ! -e $output && ! -e $text_output ]] || { printf 'Каталог попытки уже содержит результат.\n' >&2; return 3; }
    analyzer_python -m fastqc_analyzer analyze "$@" --attempt-id "$attempt_id" --summary-output "$directory/analysis.summary.txt" \
        --text-output "$text_output" --color never --format json > "$directory/logs/stdout.log" 2> "$directory/logs/stderr.log"
    rc=$?
    cp -- "$directory/logs/stderr.log" "$text_output.stderr" || :
    cat -- "$directory/logs/stderr.log" >&2
    if (( rc == 0 )); then
        analyzer_python -m ngsme_history.cycle verify-analysis --context "$HISTORY_CONTEXT" --input "$output" || rc=3
    fi
    return "$rc"
}

show_analyzer_text() {
    local file=$1 json=${1%.txt}.json
    if (( FULLSCREEN )); then
        draw_window
        line 10 'FastQC Analyzer'
        if analyzer_python -m fastqc_analyzer render --input "$json" --detail summary --color "${NGSME_COLOR:-auto}" --window 2>>"$LOG_FILE"; then
            return 0
        fi
        if [[ -r ${file%.txt}.summary.txt ]]; then
            window_document 'FastQC Analyzer — сохранённое краткое заключение' "${file%.txt}.summary.txt" '[Enter] Вернуться' '^0?$'
        else
            window_notice 'FastQC Analyzer' 'Не удалось открыть заключение.' "Журнал: $LOG_FILE"
            pause_screen
        fi
    elif ! analyzer_python -m fastqc_analyzer render --input "$json" --detail summary --color "${NGSME_COLOR:-auto}"; then
        printf 'Ошибка отображения; аналитические файлы сохранены.\n' >&2
        analyzer_python -c 'import sys; from fastqc_analyzer.rendering import clean_text; print(clean_text(open(sys.argv[1],encoding="utf-8").read()))' "${file%.txt}.summary.txt" || :
        pause_screen
    fi
}

analyze_fastqc_reports() {
    local mode=se choice stage report id i=0 failures=0 saved=0 limited=0 rc count=0 trimmer=fastp variant_summary=
    local prior=$MESSAGE
    local blocked_plans=0 variant_failures=0 sample dataset
    local -a reports=("$@") args=() status=() history_args=()
    (( ${#reports[@]} > 0 )) || return 0
    [[ -z $prior ]] || progress "$prior"
    draw_window
    line 10 'FASTQC ANALYZER — интерпретация готовых ZIP'
    line 12 "Отчётов: ${#reports[@]}. FASTQ для анализа не требуются."
    line 14 'Принадлежность отчётов одной паре задаётся вами явно.'
    line "$((HEIGHT - 6))" '[1] SE: каждый отчёт отдельно (также Enter)'
    line "$((HEIGHT - 5))" '[2] PE: два отчёта одной пары'
    line "$((HEIGHT - 2))" '[0] Пропустить анализ'
    while :; do
        read_input 'Режим анализа: ' || return 0
        case "$INPUT" in
            0) MESSAGE="$prior Анализ пропущен."; return 0 ;;
            1|'') mode=se; break ;;
            2)
                if (( ${#reports[@]} == 2 )); then mode=pe; break; fi
                line 15 'Для PE выберите ровно два отчёта одной пары.' ;;
        esac
    done
    if [[ $mode == pe ]]; then
        draw_window
        line 10 'УКАЖИТЕ ОТЧЁТ R1; ВТОРОЙ БУДЕТ R2'
        line 12 "[1] ${reports[0]##*/}"
        line 13 "[2] ${reports[1]##*/}"
        line "$((HEIGHT - 2))" '[0] Отмена'
        while :; do
            read_input 'Отчёт R1: ' || return 0
            case "$INPUT" in
                1) break ;;
                2) reports=("${reports[1]}" "${reports[0]}"); break ;;
                0) return 0 ;;
            esac
        done
    fi
    if ! find_analyzer_python || ! ensure_project_dir FastQC || ! ensure_project_dir FastQC/Analysis; then
        MESSAGE=${MESSAGE:-'Не удалось подготовить анализатор.'}
        return 0
    fi
    draw_window
    line 10 'ВАРИАНТЫ ТРИММИРОВАНИЯ ПОСЛЕ АНАЛИЗА'
    line 12 '0 / Enter — только заключение; 1–21 — обработать все варианты.'
    line 13 '4 варианта: 2 слабых, предполагаемый оптимальный, чрезмерный.'
    line 14 'Каждый вариант использует исходные чтения; результаты сохраняются.'
    while :; do
        read_input 'Количество вариантов: ' || return 0
        [[ -n $INPUT ]] || INPUT=0
        if [[ $INPUT =~ ^[0-9]{1,2}$ ]] && (( 10#$INPUT <= 21 )); then count=$((10#$INPUT)); break; fi
    done
    if (( count )); then
        line 15 '[1] fastp (Enter)   [2] Trimmomatic   [3] Trim Galore'
        line 16 '[4] Cutadapt       [5] BBDuk         [6] sickle-trim'
        while :; do
            read_input 'Программа вариантов: ' || return 0
            case "$INPUT" in
                1|'') trimmer=fastp; break ;; 2) trimmer=trimmomatic; break ;;
                3) trimmer=trim-galore; break ;; 4) trimmer=cutadapt; break ;;
                5) trimmer=bbduk; break ;; 6) trimmer=sickle-trim; break ;;
            esac
        done
    fi
    stage=$(mktemp -d "$CURRENT_PROJECT/FastQC/Analysis/run-$(date '+%Y%m%d-%H%M%S')-XXXXXX") || return 0
    printf 'Результаты FastQC Analyzer: %s\n' "$stage" >> "$LOG_FILE"
    printf 'Запрошено вариантов: %s; программа: %s; режим: %s.\n' "$count" "$trimmer" "$mode" >> "$LOG_FILE"
    for report in "${reports[@]}"; do
        i=$((i + 1))
        printf -v id '%03d' "$i"
        mkdir -- "$stage/$id" || return 1
        args=("$report")
        [[ $mode != pe ]] || args+=("${reports[1]}")
        history_args=()
        if [[ -n ${NGSME_ANALYZER_METADATA:-} ]]; then
            choice=$NGSME_ANALYZER_METADATA
            [[ $choice == /* ]] || choice="$PWD/$choice"
            history_args+=(--metadata "$choice")
        fi
        if ! history_bridge analysis-start --output "$stage/$id/analysis.json" --mode "$mode" "${history_args[@]}" -- "${args[@]}" >> "$LOG_FILE" 2>&1; then
            MESSAGE='Не удалось зарегистрировать начало анализа; обработка остановлена.'; return 1
        fi
        sample=$(history_bridge get --field sample_id) || return 1
        dataset=$(history_bridge get --field dataset_id) || return 1
        args=(--r1 "$report" --mode "$mode" --sample-id "$sample" --dataset-id "$dataset" --output "$stage/$id/analysis.json"
              --artifact-ids "$stage/$id/analysis.artifact-ids.json" --project-root "$CURRENT_PROJECT" --figures-dir "$stage/$id/figures")
        [[ $mode != pe ]] || args+=(--r2 "${reports[1]}")
        (( ! count )) || args+=(--variants "$count" --trimmer "$trimmer")
        if [[ -n ${NGSME_ANALYZER_CONFIG:-} ]]; then
            choice=$NGSME_ANALYZER_CONFIG
            [[ $choice == /* ]] || choice="$PWD/$choice"
            args+=(--config "$choice")
        fi
        if [[ -n ${NGSME_ANALYZER_METADATA:-} ]]; then
            choice=$NGSME_ANALYZER_METADATA
            [[ $choice == /* ]] || choice="$PWD/$choice"
            args+=(--metadata "$choice")
        fi
        run_task "FastQC Analyzer: отчёт $i ($mode)" run_fastqc_analyzer "$stage/$id/analysis.txt" "${args[@]}"
        rc=$?
        if ! history_bridge analysis-finish --exit-code "$rc" --text "$stage/$id/analysis.txt" -- "$ANALYZER_PYTHON" -I -m fastqc_analyzer analyze "${args[@]}" --text-output "$stage/$id/analysis.txt" --color never --format text >> "$LOG_FILE" 2>&1; then
            MESSAGE='Ошибка записи заключения в историю. JSON сохранён; варианты не запущены.'; return 1
        fi
        if (( rc == 0 )); then
            if ! analyzer_python - "$stage/$id/analysis.json" > "$stage/$id.status.tmp" 2>> "$LOG_FILE" <<'PY'
import json, sys
sys.stdout.reconfigure(encoding='utf-8', newline='\n')
with open(sys.argv[1], encoding='utf-8') as stream:
    result = json.load(stream)
if result.get('result_type') == 'fastqc.analysis':
    result = result['extensions']['ngsme.legacy']
decision = result['decision']
plan = result.get('variant_plan', {}).get('status', 'not_requested')
assert decision in ('RECOMMENDED', 'CONSIDER', 'NOT_INDICATED', 'INSUFFICIENT_DATA')
assert plan in ('ready', 'blocked', 'not_requested')
print(decision)
print(plan)
PY
            then
                failures=$((failures + 1))
                printf 'Не удалось прочитать статус заключения %s.\n' "$stage/$id/analysis.json" >> "$LOG_FILE"
                [[ $mode != pe ]] || break
                continue
            fi
            mapfile -t status < "$stage/$id.status.tmp"
            rm -f -- "$stage/$id.status.tmp"
            saved=$((saved + 1))
            [[ ${status[0]} != INSUFFICIENT_DATA ]] || limited=$((limited + 1))
            printf 'Заключение: %s; план вариантов: %s.\n' "${status[0]}" "${status[1]}" >> "$LOG_FILE"
            cat -- "$stage/$id/analysis.txt" >> "$LOG_FILE"
            show_analyzer_text "$stage/$id/analysis.txt"
            if (( count )); then
                if [[ ${status[1]} == ready ]]; then
                    execute_analyzer_variants "$stage/$id/analysis.json" "$stage/$id-variants" "$count" "$trimmer" "$mode" "$report" "${reports[1]:-}" || variant_failures=$((variant_failures + 1))
                else
                    blocked_plans=$((blocked_plans + 1))
                    MESSAGE='Варианты заблокированы: причины указаны в заключении и журнале.'
                fi
                progress "$MESSAGE"
                printf '%s\n' "$MESSAGE" >> "$LOG_FILE"
                variant_summary+=" $MESSAGE"
            fi
        else
            failures=$((failures + 1))
            printf 'FastQC Analyzer: код %s, вход %s. Исходный ZIP сохранён.\n' "$rc" "$report" >> "$LOG_FILE"
            # A failed textual stream is not a published conclusion.
            mv -- "$stage/$id/analysis.txt" "$stage/$id.failed.txt" 2>/dev/null || :
        fi
        [[ $mode != pe ]] || break
    done
    if (( blocked_plans || variant_failures )); then
        variant_summary="Варианты: заблокировано планов $blocked_plans; ошибок выполнения $variant_failures."
    fi
    MESSAGE="${variant_summary:+$variant_summary }Заключений сохранено: $saved; ошибок анализатора: $failures; недостаточно данных: $limited. FastQC/Analysis/."
}

analyze_existing_fastqc() {
    local report page=0 size=$((HEIGHT - 15)) start end i token valid
    local -a reports=() chosen=() tokens=()
    FASTQC_REPORTS=() FASTQC_INPUTS=()
    if [[ -L $CURRENT_PROJECT/FastQC ]]; then MESSAGE='FastQC не должен быть ссылкой.'; return 0; fi
    for report in "$CURRENT_PROJECT/FastQC/"*_fastqc.zip; do
        [[ -f $report && ! -L $report && $report != *[$'\001'-$'\037'$'\177']* ]] && reports+=("$report")
    done
    if (( ${#reports[@]} == 0 )); then
        MESSAGE='В FastQC/ нет готовых ZIP-отчётов.'; return 0
    fi
    while :; do
        draw_window
        start=$((page * size)); end=$((start + size))
        (( end <= ${#reports[@]} )) || end=${#reports[@]}
        line 10 'FASTQC ANALYZER — выберите один отчёт или пару'
        for ((i=start; i<end; i++)); do
            line "$((11 + i - start))" "[$((i + 1))] ${reports[i]##*/}"
        done
        line "$((HEIGHT - 4))" 'Для пары введите два номера через пробел, например 1 2.'
        line "$((HEIGHT - 2))" '[0] Назад   [>] Следующая страница   [<] Предыдущая'
        read_input 'Номера отчётов: ' || return 0
        case "$INPUT" in
            0) return 0 ;;
            '>') (( end < ${#reports[@]} )) && page=$((page + 1)); continue ;;
            '<') (( page > 0 )) && page=$((page - 1)); continue ;;
        esac
        IFS=' ' read -r -a tokens <<< "$INPUT"
        valid=1; chosen=()
        (( ${#tokens[@]} >= 1 && ${#tokens[@]} <= 2 )) || valid=0
        for token in "${tokens[@]}"; do
            if [[ ! $token =~ ^[0-9]+$ || ${#token} -gt 9 ]]; then valid=0; break; fi
            i=$((10#$token - 1))
            if (( i < 0 || i >= ${#reports[@]} )); then valid=0; break; fi
            chosen+=("${reports[i]}")
        done
        if (( valid )) && [[ ${chosen[0]} != "${chosen[1]:-}" ]]; then break; fi
    done
    if start_project_operation fastqc-analyzer; then analyze_fastqc_reports "${chosen[@]}"; fi
    finish_project_operation
}

read_stem() {
    READ_STEM=${1##*/}
    READ_STEM=${READ_STEM%.gz}
    READ_STEM=${READ_STEM%.fastq}
    READ_STEM=${READ_STEM%.fq}
}

build_trim_pairs() {
    local file key mate
    local -A first=() second=()
    local -a keys=()
    TRIM_R1=() TRIM_R2=()
    for file in "${FASTQ_FILES[@]}"; do
        read_stem "$file"
        # Pair only within one directory; lane suffixes such as _001 are retained.
        if [[ ! $READ_STEM =~ ^(.*[._-])(R?)([12])([._][0-9]+)?$ ]]; then
            return 1
        fi
        key="${file%/*}/${BASH_REMATCH[1]}${BASH_REMATCH[2]}@${BASH_REMATCH[4]}"
        mate=${BASH_REMATCH[3]}
        if [[ $mate == 1 ]]; then
            [[ ! ${first["$key"]:-} ]] || return 1
            first["$key"]=$file; keys+=("$key")
        else
            [[ ! ${second["$key"]:-} ]] || return 1
            second["$key"]=$file
        fi
    done
    (( ${#keys[@]} * 2 == ${#FASTQ_FILES[@]} )) || return 1
    for key in "${keys[@]}"; do
        [[ ${second["$key"]:-} ]] || return 1
        TRIM_R1+=("${first["$key"]}")
        TRIM_R2+=("${second["$key"]}")
    done
}

validate_trim_reads() {
    # Streaming validation bounds memory even for large, compressed inputs.
    # Empty outputs are valid when all reads were filtered; empty inputs are not.
    local mode=$1 allow_empty=$2
    shift 2
    "$PYTHON_BIN" - "$mode" "$allow_empty" "$@" <<'PY'
import gzip
import itertools
import sys

def records(path):
    opener = gzip.open if path.endswith('.gz') else open
    with opener(path, 'rb') as stream:
        for number in itertools.count(1):
            header = stream.readline()
            if not header:
                return
            seq, sep, qual = stream.readline(), stream.readline(), stream.readline()
            if not (header.startswith(b'@') and sep.startswith(b'+')
                    and all(s.endswith(b'\n') for s in (header, seq, sep, qual))):
                raise ValueError(f'{path}: invalid FASTQ record {number}')
            seq, qual = seq.rstrip(b'\r\n'), qual.rstrip(b'\r\n')
            if not seq or len(seq) != len(qual) or any(q < 33 or q > 126 for q in qual):
                raise ValueError(f'{path}: invalid sequence/quality at record {number}')
            name = header[1:].split()[0]
            if name.endswith((b'/1', b'/2')):
                name = name[:-2]
            yield name

try:
    paths = sys.argv[3:]
    total = 0
    if sys.argv[1] == 'PE':
        for left, right in itertools.zip_longest(records(paths[0]), records(paths[1])):
            if left is None or right is None or left != right:
                raise ValueError('R1/R2: different read IDs, order or record counts')
            total += 2
    else:
        total = sum(1 for path in paths for _ in records(path))
    if not total and sys.argv[2] != 'yes':
        raise ValueError('No input reads')
    print(f'FASTQ verified: reads={total}; files={paths}', flush=True)
except (OSError, EOFError, ValueError, IndexError) as error:
    print(f'ERROR: {error}', file=sys.stderr)
    sys.exit(1)
PY
}

execute_analyzer_variants() {
    local analysis=$1 folder=$2 count=$3 tool=$4 mode=$5 report=$6 second=$7
    local i j file index rc good=0 bad=0 settings policy adapter label
    local -a candidates=() bound=() values=()
    [[ $mode != se ]] || second=
    mkdir -- "$folder" || { MESSAGE='Не удалось создать папку вариантов.'; return 1; }
    # Fresh FastQC has an exact mapping to selected inputs. Existing ZIPs require
    # unique matches among current targets; filenames from reports are never paths.
    for file in "$report" "$second"; do
        [[ -n $file ]] || continue
        [[ $mode == pe || $file == "$report" ]] || continue
        for ((j=0; j<${#FASTQC_REPORTS[@]}; j++)); do
            [[ ${FASTQC_REPORTS[j]} != "$file" ]] || candidates+=("${FASTQC_INPUTS[j]}")
        done
    done
    if (( ${#candidates[@]} == 0 )); then
        collect_targets || return 1
        candidates=("${FASTQ_FILES[@]}")
    fi
    if ! analyzer_python - "$analysis" "${candidates[@]}" > "$folder/input-indices.txt" 2>> "$LOG_FILE" <<'PY'
import sys
from pathlib import Path
from fastqc_analyzer.variants import load_analysis
sys.stdout.reconfigure(encoding='utf-8', newline='\n')
try:
    result = load_analysis(sys.argv[1])
    if result['variant_plan']['status'] != 'ready':
        raise ValueError('; '.join(result['variant_plan']['blocked_reasons']))
    used = set()
    for report in result['input_reports']:
        matches = [i for i, p in enumerate(sys.argv[2:]) if Path(p).name == report['source_filename'] and Path(p).is_file()]
        if len(matches) != 1:
            raise ValueError('Для каждого отчёта нужен ровно один выбранный исходный FASTQ: ' + str(report['source_filename']))
        resolved = Path(sys.argv[2 + matches[0]]).resolve()
        if resolved in used:
            raise ValueError('R1 и R2 должны быть разными исходными файлами')
        used.add(resolved)
        print(matches[0])
except Exception as e:
    print(str(e), file=sys.stderr)
    sys.exit(2)
PY
    then
        MESSAGE='Варианты не запущены: не удалось проверить план или сопоставить исходные FASTQ. См. журнал.'
        return 1
    fi
    mapfile -t bound < "$folder/input-indices.txt"
    [[ ${#bound[@]} == 1 && $mode == se || ${#bound[@]} == 2 && $mode == pe ]] || return 1
    TRIM_R1=() TRIM_R2=()
    for index in "${bound[@]}"; do [[ $index =~ ^[0-9]+$ ]] && (( index < ${#candidates[@]} )) || return 1; done
    TRIM_R1=("${candidates[${bound[0]}]}")
    [[ $mode != pe ]] || TRIM_R2=("${candidates[${bound[1]}]}")
    trimmer_info "$tool" || return 1
    index=$TRIM_TOOL_INDEX
    resolve_project_tool "$index" || return 1
    for ((i=1; i<=count; i++)); do
        printf -v label 'variant-%02d' "$i"
        settings="$folder/$label.json"
        if ! analyzer_python -m fastqc_analyzer export-variant --analysis "$analysis" --index "$i" --output "$settings" >> "$LOG_FILE" 2>&1; then
            MESSAGE='Ошибка экспорта настроек варианта. См. журнал.'; return 1
        fi
        # JSON is the interchange format. Only validated numeric fields and an enum
        # are read; commands are fixed arrays below, never eval or shell fragments.
        analyzer_python -c 'import json,sys; sys.stdout.reconfigure(newline="\n"); p=json.load(open(sys.argv[1],encoding="utf-8"))["parameters"]; print(p["quality_threshold"]); print(p["minimum_length"]); print(p["window_size"]); print(p["adapter_policy"])' \
            "$settings" > "$folder/parameters.tmp" 2>> "$LOG_FILE" || return 1
        mapfile -t values < "$folder/parameters.tmp"
        [[ ${#values[@]} == 4 && ${values[0]} =~ ^[0-9]+$ && ${values[1]} =~ ^[0-9]+$ && ${values[2]} =~ ^[0-9]+$ ]] || return 1
        policy=${values[3]}; adapter=
        [[ $policy != provided ]] || adapter="${settings%.json}.adapters.fa"
        local proposal
        proposal=$(analyzer_python -c 'import json,sys; print(json.load(open(sys.argv[1],encoding="utf-8"))["id"])' "$settings") || return 1
        if ! history_bridge education-select --proposal-id "$proposal" -- "${TRIM_R1[@]}" "${TRIM_R2[@]}" >> "$LOG_FILE" 2>&1; then
            MESSAGE='Учебный вариант не зарегистрирован; выполнение остановлено.'; return 1
        fi
        trim_batch "$tool" "${mode^^}" "${values[0]}" "${values[1]}" "${values[2]}" "$label" "$policy" "$adapter"
        rc=$?
        if (( rc == 0 )); then
            cp -- "$settings" "$LAST_TRIM_OUTPUT/parameters.json" || rc=1
        fi
        if (( rc == 0 )); then good=$((good + 1)); else bad=$((bad + 1)); fi
        analyzer_python - "$settings" "$rc" "$LAST_TRIM_OUTPUT" "$LAST_TRIM_REPORTS" "$LAST_TRIM_STAGE" "$LOG_FILE" "$MESSAGE" <<'PY' >> "$LOG_FILE" 2>&1
import json, sys
from pathlib import Path
from fastqc_analyzer.reporting import atomic_write, json_text
settings, rc, reads, reports, staging, log, message = sys.argv[1:]
result = json.loads(Path(settings).read_text(encoding='utf-8'))
result['execution'] = {'status': 'success' if rc == '0' else 'failed', 'exit_code': int(rc),
    'reads_directory': reads, 'reports_directory': reports, 'staging_directory': staging,
    'log': log, 'message': message, 'optimality_verified': False}
atomic_write(Path(settings).with_suffix('.execution.json'), json_text(result))
PY
        if (( $? != 0 )); then MESSAGE='Не удалось сохранить журнал выполнения вариантов.'; return 1; fi
    done
    rm -f -- "$folder/parameters.tmp" "$folder/input-indices.txt"
    MESSAGE="Варианты: успешно $good из $count; ошибок $bad. Параметры и журнал — FastQC/Analysis/."
    (( bad == 0 ))
}

trimmer_info() {
    case "$1" in
        fastp) TRIM_TOOL_INDEX=3; TRIM_COMMAND=fastp ;;
        trimmomatic) TRIM_TOOL_INDEX=2; TRIM_COMMAND=trimmomatic ;;
        trim-galore) TRIM_TOOL_INDEX=5; TRIM_COMMAND=trim_galore ;;
        cutadapt) TRIM_TOOL_INDEX=6; TRIM_COMMAND=cutadapt ;;
        bbduk) TRIM_TOOL_INDEX=7; TRIM_COMMAND=bbduk.sh ;;
        sickle-trim) TRIM_TOOL_INDEX=8; TRIM_COMMAND=sickle ;;
        *) MESSAGE='Неизвестная программа триммирования'; return 2 ;;
    esac
}

publish_galore_read() {
    # Trim Galore 0.6 and 2.x mirror input compression; 2.x has no --gzip flag.
    local source=$1 target=$2
    if [[ -f $source.gz ]]; then
        mv -nT -- "$source.gz" "$target" && [[ ! -e $source.gz ]]
    elif [[ -f $source ]]; then
        gzip -n -c -- "$source" > "$target" && rm -- "$source"
    else
        MESSAGE='Trim Galore не создал ожидаемый FASTQ. Временные файлы сохранены.'
        return 1
    fi
}

trim_batch() {
    local tool=$1 mode=$2 i stage run tag stem r1 r2 o1 o2 u1 u2 html json summary
    local quality=${3:-20} minimum=${4:-36} window=${5:-4} label=${6:-} policy=${7:-legacy} adapter=${8:-}
    local operation_mask=${9:-legacy} quality_on=1
    local read_base=${TRIM_DESTINATION:-$CURRENT_PROJECT/FastQ/Trimmed}
    local report_base=${TRIM_REPORT_DESTINATION:-$CURRENT_PROJECT/$tool}
    [[ $operation_mask == legacy || $operation_mask == *QUALITY_TRIMMING* ]] || quality_on=0
    LAST_TRIM_OUTPUT= LAST_TRIM_REPORTS= LAST_TRIM_STAGE=
    if [[ $tool == fastp ]] && (( quality < 1 || quality > 30 )); then
        MESSAGE='fastp: порог --cut_right_mean_quality должен быть Q1–Q30. Повторите анализ для нового плана.'
        return 2
    fi
    if [[ $tool == trimmomatic && $policy == provided && $adapter == *:* ]]; then
        MESSAGE='ILLUMINACLIP не поддерживает двоеточие в пути файла адаптеров. Перенесите проект или выберите fastp.'
        return 1
    fi
    local -a inputs=() outputs=() args=()
    trimmer_info "$tool" || return 2
    local tool_index=$TRIM_TOOL_INDEX command=$TRIM_COMMAND galore_dir adapter_sequence=
    case "$policy" in legacy|off|auto|provided) ;; *) MESSAGE='Неизвестный режим адаптеров'; return 2 ;; esac
    if [[ $tool == trim-galore && $policy == off || $tool == sickle-trim && $policy == provided ||
          $policy == auto && $tool != fastp && $tool != trim-galore ]]; then
        MESSAGE='Выбранная программа не поддерживает этот режим адаптеров.'; return 2
    fi
    if [[ $tool == trim-galore && $policy == provided ]]; then
        # Serialization only; adapter identity is supplied by the analyzer, not inferred here.
        adapter_sequence=$("$PYTHON_BIN" - "$adapter" <<'PY'
import sys
from pathlib import Path
entries = Path(sys.argv[1]).read_text().split('>')[1:]
if len(entries) != 1:
    sys.exit('Trim Galore requires exactly one confirmed adapter in this profile')
sequence = ''.join(entries[0].splitlines()[1:]).upper()
if not sequence or set(sequence) - set('ACGTN'):
    sys.exit('Invalid adapter sequence')
print(sequence)
PY
        ) || return 2
    fi
    ensure_project_dir FastQ && ensure_project_dir FastQ/Trimmed && ensure_project_dir "$tool" || return 1
    mkdir -p -- "$read_base" "$report_base" || return 1
    # Validate the entire input plan before starting the first trimming job.
    for ((i=0; i<${#TRIM_R1[@]}; i++)); do
        inputs=("${TRIM_R1[i]}")
        [[ $mode == PE ]] && inputs+=("${TRIM_R2[i]}")
        if ! run_task "Проверка входных чтений $((i + 1))/${#TRIM_R1[@]}" \
            validate_trim_reads "$mode" no "${inputs[@]}"; then
            MESSAGE='Входные FASTQ или пары R1/R2 не прошли проверку. См. журнал.'
            return 1
        fi
    done
    stage=$(mktemp -d "$read_base/.${tool}-${label:+$label-}$(date '+%Y%m%d-%H%M%S')-XXXXXX") || return 1
    LAST_TRIM_STAGE=$stage
    run=${stage##*/}; run=${run#.}
    mkdir -- "$stage/reads" "$stage/reports" || return 1
    printf 'Временный каталог триммирования: %s\n' "$stage" >> "$LOG_FILE"
    printf 'output_prefix\tmode\tinput_R1\tinput_R2\n' > "$stage/reads/inputs.tsv" || return 1
    for ((i=0; i<${#TRIM_R1[@]}; i++)); do
        r1=${TRIM_R1[i]}; r2=${TRIM_R2[i]:-}
        read_stem "$r1"; stem=$READ_STEM
        # A numeric prefix separates identical basenames from different directories.
        printf -v tag '%03d-%s' "$((i + 1))" "${stem:0:100}"
        o1="$stage/reads/${tag}_R1.fastq.gz"
        o2="$stage/reads/${tag}_R2.fastq.gz"
        u1="$stage/reads/${tag}_unpaired1.fastq.gz"
        u2="$stage/reads/${tag}_unpaired2.fastq.gz"
        html="$stage/reports/$tag.html"; json="$stage/reports/$tag.json"
        summary="$stage/reports/$tag.summary.txt"
        inputs=("$r1"); outputs=("$o1")
        if [[ $mode == PE ]]; then
            inputs+=("$r2"); outputs+=("$o2" "$u1" "$u2")
        else
            o1="$stage/reads/$tag.fastq.gz"; outputs=("$o1")
        fi
        printf '%s\t%s\t%s\t%s\n' "$tag" "$mode" "$r1" "$r2" >> "$stage/reads/inputs.tsv" || return 1
        if [[ $tool == fastp ]]; then
            args=(-i "$r1" -o "$o1" --html "$html" --json "$json" --thread "${NGSME_THREADS:-2}")
            (( ! quality_on )) || args+=(--cut_right --cut_right_window_size "$window" --cut_right_mean_quality "$quality")
            if (( minimum > 0 )); then args+=(--length_required "$minimum"); else args+=(--disable_length_filtering); fi
            [[ $operation_mask == legacy ]] || args+=(--disable_quality_filtering --disable_trim_poly_g)
            if [[ $mode == PE ]]; then
                args+=(-I "$r2" -O "$o2" --unpaired1 "$u1" --unpaired2 "$u2")
                [[ $policy != auto && $policy != legacy ]] || args+=(--detect_adapter_for_pe)
            fi
            [[ $policy != off ]] || args+=(--disable_adapter_trimming)
            [[ $policy != provided ]] || args+=(--adapter_fasta "$adapter")
        elif [[ $tool == trimmomatic ]]; then
            args=("$mode" -threads "${NGSME_THREADS:-2}" -phred33 -summary "$summary")
            [[ $mode == PE ]] && args+=(-validatePairs)
            args+=("${inputs[@]}" "$o1")
            [[ $mode == PE ]] && args+=("$u1" "$o2" "$u2")
            [[ $policy != provided ]] || args+=("ILLUMINACLIP:$adapter:2:30:10")
            (( ! quality_on )) || args+=("SLIDINGWINDOW:$window:$quality")
            (( minimum <= 0 )) || args+=("MINLEN:$minimum")
        elif [[ $tool == cutadapt ]]; then
            args=(-j "${NGSME_THREADS:-2}" --quality-base 33 -q "$((quality * quality_on))" -m "$minimum" --json "$json" -o "$o1")
            outputs=("$o1")
            if [[ $mode == PE ]]; then args+=(-p "$o2" --pair-filter=any); outputs+=("$o2"); fi
            if [[ $policy == provided ]]; then
                args+=(-a "file:$adapter")
                [[ $mode != PE ]] || args+=(-A "file:$adapter")
            fi
            args+=("${inputs[@]}")
        elif [[ $tool == bbduk ]]; then
            args=("-Xmx${NGSME_MEMORY_MB:-1024}m" "threads=${NGSME_THREADS:-2}" "in=$r1" "out=$o1" qin=33 interleaved=f "qtrim=$([[ $quality_on == 1 ]] && printf r || printf f)" "trimq=$quality" "minlen=$minimum" overwrite=f)
            outputs=("$o1")
            if [[ $mode == PE ]]; then args+=("in2=$r2" "out2=$o2" requirebothbad=f); outputs+=("$o2"); fi
            [[ $policy != provided ]] || args+=("ref=$adapter" ktrim=r k=23 mink=11 hdist=1)
        elif [[ $tool == sickle-trim ]]; then
            args=("${mode,,}" -f "$r1" -t sanger -o "$o1" -q "$((quality * quality_on))" -l "$minimum" -g -x)
            outputs=("$o1")
            if [[ $mode == PE ]]; then
                u1="$stage/reads/${tag}_singletons.fastq.gz"
                args+=(-r "$r2" -p "$o2" -s "$u1"); outputs+=("$o2" "$u1")
            fi
        elif [[ $tool == trim-galore ]]; then
            galore_dir="$stage/reports/$tag.trim-galore"
            mkdir -- "$galore_dir" || return 1
            args=(--quality "$((quality * quality_on))" --length "$minimum" --phred33 --cores "${NGSME_THREADS:-1}" --basename "$tag" --output_dir "$galore_dir")
            outputs=("$o1")
            if [[ $mode == PE ]]; then args+=(--paired); outputs+=("$o2"); fi
            if [[ $policy == provided ]]; then
                args+=(--adapter "$adapter_sequence")
                [[ $mode != PE ]] || args+=(--adapter2 "$adapter_sequence")
            fi
            args+=("${inputs[@]}")
        fi
        printf '\nКоманда: %q ' "$tool" >> "$LOG_FILE"
        printf '%q ' "${args[@]}" >> "$LOG_FILE"
        printf '\n' >> "$LOG_FILE"
        if ! run_task "$tool: $((i + 1))/${#TRIM_R1[@]} ($mode)" run_project_tool "$tool_index" "$command" "${args[@]}"; then
            MESSAGE='Ошибка триммирования. Временные файлы сохранены; см. журнал.'
            return 1
        fi
        if [[ $tool == fastp ]]; then
            if [[ ! -s $html || ! -s $json ]]; then
                MESSAGE='fastp не создал HTML/JSON отчёты. См. журнал.'; return 1
            fi
        elif [[ $tool == trimmomatic && ! -s $summary ]]; then
            MESSAGE='Trimmomatic не создал сводку. См. журнал.'; return 1
        fi
        if [[ $tool != fastp && $tool != trimmomatic ]]; then
            cp -- "$LAST_TOOL_LOG" "$summary" || return 1
            if [[ $tool == cutadapt && ! -s $json ]]; then MESSAGE='Cutadapt не создал JSON-отчёт'; return 1; fi
            if [[ $tool == trim-galore ]]; then
                if [[ $mode == PE ]]; then
                    publish_galore_read "$galore_dir/${tag}_val_1.fq" "$o1" &&
                    publish_galore_read "$galore_dir/${tag}_val_2.fq" "$o2" || return 1
                else
                    publish_galore_read "$galore_dir/${tag}_trimmed.fq" "$o1" || return 1
                fi
            fi
        fi
        if ! run_task 'Проверка обработанных FASTQ' validate_trim_reads SE yes "${outputs[@]}"; then
            MESSAGE='Обработанные FASTQ не прошли проверку. См. журнал.'; return 1
        fi
        if [[ $mode == PE ]] && ! run_task 'Проверка обработанных пар R1/R2' validate_trim_reads PE yes "$o1" "$o2"; then
            MESSAGE='Обработанные пары R1/R2 не прошли проверку. См. журнал.'; return 1
        fi
    done
    if [[ -e $read_base/$run || -L $read_base/$run ||
          -e $report_base/$run || -L $report_base/$run ]]; then
        MESSAGE='Конфликт имён папок результата. Временные файлы сохранены.'; return 1
    fi
    printf 'Папки назначения: %s/%s ; %s/%s\n' \
        "$read_base" "$run" "$report_base" "$run" >> "$LOG_FILE"
    if ! mv -nT -- "$stage/reports" "$report_base/$run" || [[ -e $stage/reports ]] ||
       ! mv -nT -- "$stage/reads" "$read_base/$run" || [[ -e $stage/reads ]]; then
        MESSAGE='Ошибка сохранения результата. Расположение файлов — в журнале.'; return 1
    fi
    rmdir -- "$stage" 2>/dev/null || :
    LAST_TRIM_OUTPUT="$read_base/$run"
    LAST_TRIM_REPORTS="$report_base/$run"
    LAST_TRIM_STAGE=
    printf 'Чтения: %s/FastQ/Trimmed/%s\nОтчёты: %s/%s/%s\n' \
        "$CURRENT_PROJECT" "$run" "$CURRENT_PROJECT" "$tool" "$run" >> "$LOG_FILE"
    MESSAGE="$tool: готово, наборов ${#TRIM_R1[@]}. Чтения в FastQ/Trimmed/."
}

process_trimming() {
    local tool=$1 mode choice file
    if ! collect_targets; then
        draw_window; line 12 "$MESSAGE"; pause_screen; return 0
    fi
    while :; do
        draw_window
        line 10 "ТРИММИРОВАНИЕ: $tool"
        line 12 "Целевых файлов: ${#FASTQ_FILES[@]}. Укажите тип чтений."
        line 14 'SE — каждый файл отдельно; PE — согласованные пары R1/R2.'
        line "$((HEIGHT - 6))" '[1] Одиночные чтения (SE)'
        line "$((HEIGHT - 5))" '[2] Парные чтения (PE)'
        line "$((HEIGHT - 2))" '[0] Назад'
        read_input 'Режим: ' || return 0
        case "$INPUT" in 1) mode=SE; break ;; 2) mode=PE; break ;; 0) return 0 ;; esac
    done
    TRIM_R1=() TRIM_R2=()
    if [[ $mode == SE ]]; then
        TRIM_R1=("${FASTQ_FILES[@]}")
    elif ! build_trim_pairs; then
        draw_window
        if (( ${#FASTQ_FILES[@]} == 2 )); then
            line 10 'УКАЖИТЕ ФАЙЛ R1 (второй файл будет R2)'
            line 12 "[1] ${FASTQ_FILES[0]#"$CURRENT_PROJECT/FastQ/"}"
            line 13 "[2] ${FASTQ_FILES[1]#"$CURRENT_PROJECT/FastQ/"}"
            line "$((HEIGHT - 2))" '[0] Отмена'
            while :; do
                read_input 'Номер файла R1: ' || return 0
                case "$INPUT" in
                    1) TRIM_R1=("${FASTQ_FILES[0]}"); TRIM_R2=("${FASTQ_FILES[1]}"); break ;;
                    2) TRIM_R1=("${FASTQ_FILES[1]}"); TRIM_R2=("${FASTQ_FILES[0]}"); break ;;
                    0) return 0 ;;
                esac
            done
        else
            MESSAGE='Пары не определены. Выберите одну пару или имена _R1/_R2, _1/_2.'
            line 12 "$MESSAGE"; pause_screen; return 0
        fi
    fi
    draw_window
    line 10 "$tool — $mode, наборов: ${#TRIM_R1[@]}"
    line 12 'Параметры: Phred+33; качество 20, длина от 36 нт.'
    case "$tool" in
        fastp) line 13 'Окно 4; автоопределение адаптеров; стандартные фильтры.' ;;
        trimmomatic) line 13 'SLIDINGWINDOW:4:20 MINLEN:36; без адаптеров.' ;;
        trim-galore) line 13 'Качество + автоопределение адаптеров; PE: только полные пары.' ;;
        cutadapt) line 13 'Обрезка 3′ по качеству; без адаптеров; PE: полные пары.' ;;
        bbduk) line 13 'qtrim=r, trimq=20; без адаптеров; PE: полные пары.' ;;
        sickle-trim) line 13 'Адаптивное окно, только 3′; без адаптеров; singletons отдельно.' ;;
    esac
    line 14 'Исходные данные сохраняются. Результат — в отдельной папке.'
    line 15 "R1: ${TRIM_R1[0]#"$CURRENT_PROJECT/FastQ/"}"
    [[ $mode != PE ]] || line 16 "R2: ${TRIM_R2[0]#"$CURRENT_PROJECT/FastQ/"}"
    line "$((HEIGHT - 6))" '[1] Запустить обработку с этими параметрами'
    line "$((HEIGHT - 2))" '[0] Отмена'
    while :; do
        read_input 'Действие: ' || return 0
        case "$INPUT" in 1) break ;; 0) return 0 ;; esac
    done
    draw_window
    line 10 "ТРИММИРОВАНИЕ: $tool ($mode)"
    if start_project_operation "$tool"; then
        trimmer_info "$tool" || return 0
        choice=$TRIM_TOOL_INDEX
        # Recheck paths after the menus, before invoking any external program.
        for file in "${FASTQ_FILES[@]}"; do
            if ! safe_read_path "$file"; then
                MESSAGE='Целевой файл стал недоступен. Обновите выбор файлов.'
                finish_project_operation; return 0
            fi
        done
        if resolve_project_tool "$choice"; then trim_batch "$tool" "$mode" || :; fi
    fi
    finish_project_operation
}

trimming_menu() {
    while :; do
        draw_window
        line 10 'ТРИММИРОВАНИЕ — выбор программы'
        line 11 'Чтения: FastQ/Trimmed/; отчёты: папка выбранной программы.'
        line 13 '[1] fastp'
        line 14 '[2] Trimmomatic'
        line 15 '[3] Trim Galore'
        line 16 '[4] Cutadapt'
        line 17 '[5] BBDuk'
        line 18 '[6] sickle-trim'
        line 19 "$MESSAGE"
        line "$((HEIGHT - 2))" '[0] Назад'
        read_input 'Программа: ' || return 0
        case "$INPUT" in
            1) process_trimming fastp ;;
            2) process_trimming trimmomatic ;;
            3) process_trimming trim-galore ;;
            4) process_trimming cutadapt ;;
            5) process_trimming bbduk ;;
            6) process_trimming sickle-trim ;;
            0) return 0 ;;
        esac
    done
}

source "$NGSME_ROOT/lib/project_lock.sh"
source "$NGSME_ROOT/lib/full_cycle.sh"
source "$NGSME_ROOT/lib/mapping.sh"
source "$NGSME_ROOT/lib/variant_calling.sh"
source "$NGSME_ROOT/lib/genome_cycle.sh"
source "$NGSME_ROOT/lib/quality.sh"

main() {
    local choice
    if ! check_project_root; then printf 'NGSMe: %s\n' "$MESSAGE" >&2; return 2; fi
    trap cleanup EXIT
    trap 'exit 130' INT
    trap 'exit 143' TERM
    if [[ ${1:-} == --map ]]; then
        shift
        mapping_cli "$@"
        return $?
    fi
    if [[ ${1:-} == --full-cycle ]]; then
        shift
        local project_name= config= resume_id= mode= CYCLE_PDF_MODE= CYCLE_PDF_STYLE=
        while (( $# )); do
            case "$1" in
                --config|--resume|--list-resumable)
                    [[ -z $mode ]] || { printf 'Укажите только один из параметров --config, --resume или --list-resumable.\n' >&2; return 2; }
                    mode=$1
                    if [[ $mode == --list-resumable ]]; then shift; continue; fi ;;
            esac
            (( $# >= 2 )) || { printf 'После %s нужно значение.\n' "$1" >&2; return 2; }
            [[ -n $2 && $2 != --* ]] || { printf 'После %s нужно значение.\n' "$1" >&2; return 2; }
            case "$1" in
                --project) project_name=$2 ;;
                --config) config=$2 ;;
                --resume) resume_id=$2 ;;
                --report) case "$2" in brief|full|both) CYCLE_PDF_MODE=$2 ;; *) printf 'Режим отчёта: brief, full или both.\n' >&2; return 2 ;; esac ;;
                --report-style) CYCLE_PDF_STYLE=$2 ;;
                *) printf 'Неизвестный аргумент: %s\n' "$1" >&2; return 2 ;;
            esac
            shift 2
        done
        valid_project_name "$project_name" && [[ -n $mode ]] || {
            printf 'Нужны --project ИМЯ и один из параметров --config JSON, --resume RUN_ID, --resume latest или --list-resumable.\n' >&2
            return 2
        }
        CURRENT_PROJECT="$PROJECTS_ROOT/$project_name"
        if [[ $mode == --list-resumable ]]; then
            [[ -z $CYCLE_PDF_MODE && -z $CYCLE_PDF_STYLE ]] || { printf 'При просмотре попыток отчёт не создаётся.\n' >&2; return 2; }
            genome_resume_list
            return $?
        fi
        if [[ -n $CYCLE_PDF_STYLE ]]; then
            [[ -n $CYCLE_PDF_MODE && -f $CYCLE_PDF_STYLE ]] || { printf 'Для --report-style нужны --report и существующий JSON.\n' >&2; return 2; }
            CYCLE_PDF_STYLE=$(realpath -- "$CYCLE_PDF_STYLE") || return 2
        fi
        if [[ $mode == --resume ]]; then
            genome_from_config '' 0 "$resume_id"
            return $?
        fi
        [[ $config == /* ]] || config="$INVOCATION_DIR/$config"
        [[ -f $config ]] || { printf 'Нет файла настроек: %s\n' "$config" >&2; return 2; }
        local schema_python
        schema_python=$(type -P python3 || type -P python || :)
        [[ -n $schema_python ]] || { init_app_home && find_conda || return 2; schema_python="$(dirname -- "$CONDA_BIN")/python"; }
        local schema
        schema=$("$schema_python" -c 'import json,sys; print(json.load(open(sys.argv[1],encoding="utf-8")).get("schema_version",""))' "$config") || return 2
        if [[ $schema == 2.0.0 ]]; then genome_from_config "$config"; return $?; fi
        [[ -z $CYCLE_PDF_MODE ]] || { printf 'Автоматический PDF поддерживается для полного цикла 2.0.0.\n' >&2; return 2; }
        full_cycle_from_config "$config"
        return $?
    fi
    init_screen
    while :; do
        show_menu
        read_input 'Введите цифру и нажмите Enter: ' drawn || break
        choice=$INPUT
        case "$choice" in
            1) install_software ;;
            2) new_project ;;
            3) my_projects ;;
            0) break ;;
            '') MESSAGE= ;;
            *) MESSAGE='Выберите 1, 2, 3 или 0 для выхода.' ;;
        esac
    done
}

if [[ ${BASH_SOURCE[0]} == "$0" ]]; then
    main "$@"
fi
