# Fixed reads_preparation.v1 route. Sourced by ngsme.sh; no standalone activation.
cycle_call() { analyzer_python -m ngsme_history.cycle "$@"; }

# All terminal output from the foreground workflow goes to the transcript.
# Only the renderer writes to the visible window while tools are running.
cycle_screen_tail() {
    local transcript=$1 row=${2:-14} item first i count=$((HEIGHT-3-${2:-14}))
    local -a WINDOW_ROWS rows=()
    (( count > 0 )) || return 0
    while IFS= read -r item; do
        window_wrap "$item"
        rows+=("${WINDOW_ROWS[@]}")
    done < <(tail -c 8192 -- "$transcript" | sed -E 's/\x1b\[[0-?]*[ -/]*[@-~]//g; s/[[:cntrl:]]/ /g; /^[[:space:]]*$/d' | tail -n "$count")
    first=$((${#rows[@]}-count))
    (( first >= 0 )) || first=0
    for ((i=0;i<count;i++)); do
        line "$((row+i))" "${rows[first+i]:-}"
    done
}

cycle_screen_header() {
    draw_window
    line 10 'ПОЛНЫЙ ЦИКЛ — ВЫПОЛНЕНИЕ'
    line "$((HEIGHT-2))" "Журнал: logs/${1##*/}"
    if [[ ${2:-} != finished ]]; then
        line 13 'Последние сообщения'
        line "$((HEIGHT-1))" 'Ctrl+C — завершить NGSMe'
    fi
}

cycle_screen_watch() {
    local transcript=$1 start=$SECONDS frame=0 rows cols size=
    local -a frames=('|' '/' '-' '\')
    while kill -0 "$$" 2>/dev/null; do
        if (( SCREEN_ACTIVE && frame%4 == 0 )) && [[ -t 1 ]] && read -r rows cols < <(stty size <&"$CYCLE_SCREEN_FD" 2>/dev/null); then
            if (( rows && cols )) && [[ $size != "$rows-$cols" ]]; then
                size="$rows-$cols"
                if (( cols < 60 || rows < 24 )); then
                    compact_window "$rows" "$cols" 'NGSMe · обработка идёт · увеличьте окно до 60×24'
                else
                    HEIGHT=$rows; WIDTH=$((cols-2)); ((WIDTH <= 100)) || WIDTH=100
                    cycle_screen_header "$transcript"
                fi
            fi
        fi
        if [[ -n $size ]] && (( cols < 60 || rows < 24 )); then frame=$((frame+1)); sleep 0.25; continue; fi
        line 11 "[${frames[frame % 4]}] Выполнение · прошло $((SECONDS - start)) с"
        if (( frame % 4 == 0 )); then cycle_screen_tail "$transcript"; fi
        frame=$((frame+1))
        sleep 0.25
    done
}

cycle_screen_stop() {
    if [[ -n ${CYCLE_SCREEN_PID:-} ]]; then
        kill -KILL "$CYCLE_SCREEN_PID" 2>/dev/null || :
        wait "$CYCLE_SCREEN_PID" 2>/dev/null || :
        CYCLE_SCREEN_PID=
    fi
}

cycle_screen_action() {
    # Existing task helpers use their plain log mode when their output is a file.
    local FULLSCREEN=0
    "$@"
}

cycle_run_screen() {
    if (( ! FULLSCREEN )); then "$@"; return $?; fi
    local CYCLE_SCREEN_FD CYCLE_SCREEN_PID= transcript rc=0 previous=$MESSAGE saved_fd WINDOW_NEXT_ROW
    local start=$SECONDS
    if ! transcript=$(mktemp -- "$CURRENT_PROJECT/logs/full-cycle-console-XXXXXX.log" 2>/dev/null); then
        MESSAGE='Не удалось создать журнал выполнения в каталоге logs проекта.'
        window_notice 'ПОЛНЫЙ ЦИКЛ — ВЫПОЛНЕНИЕ' "$MESSAGE"
        return 1
    fi
    printf 'Открытие запуска: проверка программ и истории проекта…\n' > "$transcript"
    cycle_screen_header "$transcript"
    cycle_screen_tail "$transcript"
    exec {CYCLE_SCREEN_FD}>&1
    cycle_screen_watch "$transcript" &
    CYCLE_SCREEN_PID=$!
    cycle_screen_action "$@" </dev/null >>"$transcript" 2>&1 || rc=$?
    cycle_screen_stop
    saved_fd=$CYCLE_SCREEN_FD
    CYCLE_SCREEN_FD=
    exec {saved_fd}>&-
    cycle_screen_header "$transcript" finished
    if (( rc == 0 )); then
        line 11 "[OK] Завершено за $((SECONDS - start)) с"
    else
        line 11 "[!] Выполнение остановлено · код $rc · прошло $((SECONDS - start)) с"
        if [[ -z $MESSAGE || $MESSAGE == "$previous" ]]; then
            MESSAGE="Ошибка полного цикла (код $rc). См. logs/${transcript##*/}"
        fi
    fi
    window_paragraphs 12 "$((HEIGHT-4))" "$MESSAGE"
    if (( WINDOW_NEXT_ROW < HEIGHT-4 )); then
        line "$WINDOW_NEXT_ROW" 'Последние сообщения'
        cycle_screen_tail "$transcript" "$((WINDOW_NEXT_ROW+1))"
    fi
    line "$((HEIGHT-1))" ''
    return "$rc"
}

monitor_start() {
    local run=$1 i owner=$BASHPID
    NGSME_MONITOR_RUN=${run##*/}
    NGSME_MONITOR_DIR="$run/monitoring"
    mkdir -- "$NGSME_MONITOR_DIR" || return 1
    "$ANALYZER_PYTHON" -I -m ngsme_history.monitor sample --context "$HISTORY_CONTEXT" \
        --folder "$NGSME_MONITOR_DIR" --pid "$owner" --interval "${NGSME_MONITOR_INTERVAL:-0.5}" \
        </dev/null >>"$LOG_FILE" 2>&1 &
    MONITOR_PID=$!
    for ((i=0;i<150;i++)); do
        [[ ! -f $NGSME_MONITOR_DIR/ready ]] || return 0
        kill -0 "$MONITOR_PID" 2>/dev/null || break
        sleep 0.05
    done
    printf 'Не удалось запустить монитор. Журнал: %s\n' "$LOG_FILE" >&2
    return 1
}

monitor_finish() {
    [[ -n ${MONITOR_PID:-} ]] || return 0
    local dir=$NGSME_MONITOR_DIR
    if ! : > "$dir/stop"; then
        # The project may have filled its filesystem. Still stop and reap the sampler.
        kill -TERM "$MONITOR_PID" 2>/dev/null || :
    fi
    wait "$MONITOR_PID"; local rc=$?
    MONITOR_PID=; NGSME_MONITOR_DIR=; NGSME_MONITOR_RUN=
    if (( rc==0 )); then
        "$ANALYZER_PYTHON" -I -m ngsme_history.monitor finish --context "$HISTORY_CONTEXT" --folder "$dir" >>"$LOG_FILE" 2>&1 && return 0
    fi
    cycle_call abort --context "$HISTORY_CONTEXT" --reason 'Не удалось сохранить мониторинг. См. журнал запуска.' >>"$LOG_FILE" 2>&1
    return 1
}
monitor_start_failed() {
    monitor_finish || :
    NGSME_MONITOR_DIR=; NGSME_MONITOR_RUN=
    cycle_call abort --context "$HISTORY_CONTEXT" --reason 'Не удалось запустить мониторинг. См. журнал запуска.' >>"$LOG_FILE" 2>&1 || :
    history_bridge close >>"$LOG_FILE" 2>&1 || :
    HISTORY_CONTEXT=
    release_resources
    trap 'exit 130' INT; trap 'exit 143' TERM
}
cycle_get() { cycle_call get --context "$HISTORY_CONTEXT" --field "$1"; }
json_get() { cycle_call get --input "$1" --field "$2"; }

cycle_preflight() {
    local config=$1 setup tool source i command version
    local -a indices=(1) tool_rows=()
    init_app_home && find_conda || { MESSAGE='Conda недоступна. Выполните установку софта.'; return 1; }
    mkdir -p -- "$CURRENT_PROJECT/logs" || return 1
    setup=$(mktemp -d "$CURRENT_PROJECT/logs/cycle-setup-XXXXXX") || return 1
    LOG_FILE="$setup/preflight.log"; WORK_DIR=$setup
    find_analyzer_python || return 1
    collect_environments >> "$LOG_FILE" 2>&1 || return 1
    tool=$(analyzer_python -c 'import json,sys; print(json.load(open(sys.argv[1],encoding="utf-8")).get("trimmer","trimmomatic"))' "$config") || return 1
    source=$(analyzer_python -c 'import json,sys; print(json.load(open(sys.argv[1],encoding="utf-8")).get("source","fastq"))' "$config") || return 1
    trimmer_info "$tool" || return 1
    indices+=("$TRIM_TOOL_INDEX")
    [[ $source != sra ]] || indices+=(0)
    for i in "${indices[@]}"; do
        if ! find_tool "$i" >> "$LOG_FILE" 2>&1; then
            MESSAGE="${NAMES[i]} недоступен: сначала выберите «Установка софта»."; return 1
        fi
        case "$i" in 0) command=prefetch ;; 1) command=fastqc ;; *) trimmer_info "$tool"; command=$TRIM_COMMAND ;; esac
        if [[ $command == trimmomatic ]]; then version=$(check_command "${PREFIXES[i]}" "$command" -version 2>&1)
        else version=$(check_command "${PREFIXES[i]}" "$command" --version 2>&1); fi
        [[ $? == 0 ]] || return 1
        local name=$tool
        (( i != 0 )) || name=sra-tools
        (( i != 1 )) || name=fastqc
        tool_rows+=("$name" "${PREFIXES[i]}" "$command" "$version")
    done
    analyzer_python - "$setup/tools.json" "${tool_rows[@]}" <<'PY'
import json,sys
from pathlib import Path
items=sys.argv[2:]
value={items[i]:{'prefix':items[i+1],'executable':str(Path(items[i+1])/'bin'/items[i+2]),'version':items[i+3]} for i in range(0,len(items),4)}
Path(sys.argv[1]).write_text(json.dumps(value,ensure_ascii=False),encoding='utf-8')
PY
    CYCLE_DRAFT="$setup/run_plan.json"
    if ! cycle_call prepare --config "$config" --project "$CURRENT_PROJECT" --root "$NGSME_ROOT" --tools "$setup/tools.json" --output "$CYCLE_DRAFT" >> "$LOG_FILE" 2>&1; then
        MESSAGE="План не готов. Причина в $LOG_FILE"; cat -- "$LOG_FILE"; return 1
    fi
    WORK_DIR= LOG_FILE=
}

cycle_manifest_files() {
    # Only explicitly recorded roles are used; no latest-file or basename pairing.
    analyzer_python - "$1" <<'PY'
import json,sys
x=json.load(open(sys.argv[1],encoding='utf-8'))
for role in (['SE'] if x['mode']=='se' else ['R1','R2']): print(x['roles'][role])
PY
}

cycle_qc_analysis() {
    local -x NGSME_MONITOR_PHASE=raw
    [[ $3 == baseline ]] || NGSME_MONITOR_PHASE=post
    local manifest=$1 directory=$2 phase=$3 mode sample dataset metadata education rc restored_reports=
    local FASTQC_DESTINATION="$directory/fastqc"
    local -a FASTQ_FILES=() FASTQC_REPORTS=() FASTQC_INPUTS=() args=()
    mkdir -p -- "$directory/analysis" || return 1
    mapfile -t FASTQ_FILES < <(cycle_manifest_files "$manifest")
    mode=$(json_get "$manifest" mode) || return 1
    if [[ ${GENOME_ACTIVE:-0} == 1 ]]; then
        restored_reports=$(analyzer_python -m ngsme_history.qc_resume restore "$NGSME_MONITOR_PHASE" "$HISTORY_CONTEXT") || return 1
    fi
    if [[ -n $restored_reports ]]; then
        mapfile -t FASTQC_REPORTS <<< "$restored_reports"
        FASTQC_INPUTS=("${FASTQ_FILES[@]}")
    else
        fastqc_batch || return 1
        if [[ ${GENOME_ACTIVE:-0} == 1 ]]; then
            analyzer_python -m ngsme_history.qc_resume save "$NGSME_MONITOR_PHASE" "$HISTORY_CONTEXT" "${FASTQC_REPORTS[@]}" || return 1
        fi
    fi
    metadata="$directory/metadata.json"
    analyzer_python - "$CYCLE_RUN_DIR/metadata.json" "$metadata" "$phase" <<'PY'
import json,sys
from pathlib import Path
x=json.load(open(sys.argv[1],encoding='utf-8'))
if sys.argv[3]!='baseline': x['data_state']='processed'; x.setdefault('origins',{})['data_state']='config'
Path(sys.argv[2]).write_text(json.dumps(x,ensure_ascii=False),encoding='utf-8')
PY
    history_bridge analysis-start --output "$directory/analysis/analysis.json" --mode "$mode" --metadata "$metadata" -- "${FASTQC_REPORTS[@]}" >> "$LOG_FILE" 2>&1 || return 3
    sample=$(history_bridge get --field sample_id) || return 3
    dataset=$(history_bridge get --field dataset_id) || return 3
    education=$(json_get "$CYCLE_RUN_DIR/run_plan.json" education.policy) || return 1
    [[ $education != off ]] && education=suggest
    args=(--r1 "${FASTQC_REPORTS[0]}" --mode "$mode" --sample-id "$sample" --dataset-id "$dataset"
        --metadata "$metadata" --config "$CYCLE_RUN_DIR/rules.json" --execution-tool "$CYCLE_TOOL"
        --education "$education" --project-root "$CURRENT_PROJECT" --artifact-ids "$directory/analysis/analysis.artifact-ids.json"
        --output "$directory/analysis/analysis.json" --figures-dir "$directory/analysis/figures")
    [[ $mode != pe ]] || args+=(--r2 "${FASTQC_REPORTS[1]}")
    if [[ ${GENOME_ACTIVE:-0} == 1 && $phase == baseline ]]; then args+=(--variants 1 --trimmer "$CYCLE_TOOL"); fi
    run_fastqc_analyzer "$directory/analysis/analysis.txt" "${args[@]}" >> "$LOG_FILE" 2>&1; rc=$?
    history_bridge analysis-finish --exit-code "$rc" --text "$directory/analysis/analysis.txt" -- "$ANALYZER_PYTHON" -I -m fastqc_analyzer analyze "${args[@]}" >> "$LOG_FILE" 2>&1 || return 3
    (( rc == 0 )) || return "$rc"
    analyzer_python -m fastqc_analyzer render --input "$directory/analysis/analysis.json" --detail summary --color "${NGSME_COLOR:-auto}" || printf 'Ошибка экрана; JSON и тексты сохранены.\n' >&2
    CYCLE_ANALYSIS="$directory/analysis/analysis.json"
}

cycle_processing_branch() {
    local -x NGSME_MONITOR_PHASE=post
    local baseline=$1 resolution=$2 directory=$3 mode quality minimum window policy adapter operations processing_step before_analysis before_stats
    local TRIM_DESTINATION="$directory/reads" TRIM_REPORT_DESTINATION="$directory/reports"
    local LAST_TRIM_OUTPUT= LAST_TRIM_REPORTS= LAST_TRIM_STAGE= restored_reads=
    local -a TRIM_R1=() TRIM_R2=() files=()
    mapfile -t files < <(cycle_manifest_files "$baseline")
    TRIM_R1=("${files[0]}"); [[ ${#files[@]} != 2 ]] || TRIM_R2=("${files[1]}")
    printf 'Триммирование (%s):' "$CYCLE_TOOL"
    printf ' %s' "${files[@]##*/}"
    printf '\n'
    mode=$(json_get "$baseline" mode) || return 1
    quality=$(json_get "$resolution" quality); minimum=$(json_get "$resolution" minimum_length)
    window=$(json_get "$resolution" window); policy=$(json_get "$resolution" adapter_policy); adapter=$(json_get "$resolution" adapter_fasta)
    operations=$(analyzer_python -c 'import json,sys; print(",".join(json.load(open(sys.argv[1],encoding="utf-8"))["operations"]))' "$resolution") || return 1
    if [[ ${GENOME_ACTIVE:-0} == 1 ]]; then
        restored_reads=$(analyzer_python -m ngsme_history.qc_resume restore trim "$HISTORY_CONTEXT") || return 1
    fi
    if [[ -n $restored_reads ]]; then
        LAST_TRIM_OUTPUT=$restored_reads
    else
        trim_batch "$CYCLE_TOOL" "${mode^^}" "$quality" "$minimum" "$window" cycle "$policy" "$adapter" "$operations" || return 1
    fi
    processing_step=$(history_bridge get --field last_tool_step) || return 3
    cycle_call manifest --context "$HISTORY_CONTEXT" --manifest "$baseline" --directory "$LAST_TRIM_OUTPUT" --output "$directory/dataset.json" >> "$LOG_FILE" 2>&1 || return 1
    cycle_call count --context "$HISTORY_CONTEXT" --manifest "$directory/dataset.json" --output "$directory/counts.json" >> "$LOG_FILE" 2>&1 || return 1
    if [[ ${GENOME_ACTIVE:-0} == 1 && -z $restored_reads ]]; then
        analyzer_python -m ngsme_history.qc_resume save trim "$HISTORY_CONTEXT" || return 1
    fi
    cycle_qc_analysis "$directory/dataset.json" "$directory/post" processed || return 1
    before_analysis=$(cycle_get baseline_analysis); before_stats=$(cycle_get baseline_stats)
    mkdir -p -- "$directory/comparison" || return 1
    cycle_call compare --context "$HISTORY_CONTEXT" --before "$before_analysis" --after "$CYCLE_ANALYSIS" \
        --before-stats "$before_stats" --after-stats "$directory/counts.json" --processing-step "$processing_step" --output "$directory/comparison/comparison.json" >> "$LOG_FILE" 2>&1 || return 1
    analyzer_python -m fastqc_analyzer render --input "$directory/comparison/comparison.json" --color "${NGSME_COLOR:-auto}" || printf 'Ошибка отображения сравнения. Файлы сохранены.\n' >&2
}

cycle_cancel() {
    trap '' INT TERM
    if [[ -n ${CYCLE_CHILD:-} ]]; then
        kill -TERM -- "-$CYCLE_CHILD" 2>/dev/null || :
        local n
        local grace=20
        # The concurrent mapper/merger must also unwind its child process groups.
        [[ ${GENOME_ACTIVE:-0} != 1 ]] || grace=150
        for ((n=0;n<grace;n++)); do kill -0 "$CYCLE_CHILD" 2>/dev/null || break; sleep 0.1; done
        kill -KILL -- "-$CYCLE_CHILD" 2>/dev/null || :
        wait "$CYCLE_CHILD" 2>/dev/null || :
        CYCLE_CHILD=
    fi
    if [[ -n $HISTORY_CONTEXT ]]; then
        cycle_call abort --context "$HISTORY_CONTEXT" --cancelled --reason 'Отмена пользователем' >> "$LOG_FILE" 2>&1 || :
        monitor_finish || :
        history_bridge close >> "$LOG_FILE" 2>&1 || :
        HISTORY_CONTEXT=
    fi
    exit 130
}

full_cycle_execute() {
    local MONITOR_PID=
    local -x NGSME_MONITOR_DIR= NGSME_MONITOR_RUN= NGSME_MONITOR_PHASE=raw
    local CYCLE_ACTIVE=1 CYCLE_RUN_DIR CYCLE_TOOL CYCLE_ANALYSIS NGSME_THREADS NGSME_MEMORY_MB
    local status source accession failed=0 final_status
    start_project_operation full-cycle || { printf '%s\n' "$MESSAGE" >&2; release_resources; return 1; }
    CYCLE_RUN_DIR=$(cycle_get run_directory) || return 1
    trap cycle_cancel INT TERM
    monitor_start "$CYCLE_RUN_DIR" || { monitor_start_failed; return 3; }
    CYCLE_TOOL=$(json_get "$CYCLE_DRAFT" trimmer)
    NGSME_THREADS=$(json_get "$CYCLE_DRAFT" resources.threads); NGSME_MEMORY_MB=$(json_get "$CYCLE_DRAFT" resources.memory_mb)
    source=$(json_get "$CYCLE_DRAFT" input.source)
    if [[ $source == sra ]]; then
        accession=$(json_get "$CYCLE_DRAFT" input.accession)
        sra_batch "$accession" || failed=1
    fi
    if (( ! failed )); then
        mkdir -p -- "$CYCLE_RUN_DIR/baseline"
        cycle_call manifest --context "$HISTORY_CONTEXT" --source --output "$CYCLE_RUN_DIR/baseline/dataset.json" >> "$LOG_FILE" 2>&1 &&
        cycle_call count --context "$HISTORY_CONTEXT" --manifest "$CYCLE_RUN_DIR/baseline/dataset.json" --output "$CYCLE_RUN_DIR/baseline/counts.json" >> "$LOG_FILE" 2>&1 &&
        cycle_qc_analysis "$CYCLE_RUN_DIR/baseline/dataset.json" "$CYCLE_RUN_DIR/baseline" baseline &&
        cycle_call decide --context "$HISTORY_CONTEXT" --output "$CYCLE_RUN_DIR/resolution.json" >> "$LOG_FILE" 2>&1 || failed=1
    fi
    if (( ! failed )); then
        status=$(json_get "$CYCLE_RUN_DIR/resolution.json" status)
        if [[ $status == run ]]; then
            cycle_processing_branch "$CYCLE_RUN_DIR/baseline/dataset.json" "$CYCLE_RUN_DIR/resolution.json" "$CYCLE_RUN_DIR/main" || failed=1
        else
            printf 'Основная обработка: %s. Причины: ' "$status"
            json_get "$CYCLE_RUN_DIR/resolution.json" reasons
        fi
    fi
    if (( ! failed )); then
        cycle_call education --context "$HISTORY_CONTEXT" --output "$CYCLE_RUN_DIR/education-resolution.json" >> "$LOG_FILE" 2>&1 || failed=1
        if (( ! failed )) && [[ $(json_get "$CYCLE_RUN_DIR/education-resolution.json" status) == run ]]; then
            cycle_processing_branch "$CYCLE_RUN_DIR/baseline/dataset.json" "$CYCLE_RUN_DIR/education-resolution.json" "$CYCLE_RUN_DIR/education" || failed=1
        fi
    fi
    if (( failed )); then
        cycle_call abort --context "$HISTORY_CONTEXT" --reason "Маршрут остановлен: $MESSAGE; см. журнал." >> "$LOG_FILE" 2>&1 || :
    fi
    final_status=$(cycle_get run_status) || { final_status=failed; failed=1; }
    monitor_finish || failed=1
    if ! history_bridge close >> "$LOG_FILE" 2>&1; then
        MESSAGE='Ошибка writer: полный успех не зарегистрирован.'; failed=1
    else
        final_status=$(cycle_get run_status) || { final_status=failed; failed=1; }
        MESSAGE="Полный цикл: $final_status. Результаты: $CYCLE_RUN_DIR"
    fi
    HISTORY_CONTEXT=
    printf '%s\nЖурнал: %s\n' "$MESSAGE" "$LOG_FILE"
    release_resources
    trap 'exit 130' INT; trap 'exit 143' TERM
    [[ $final_status == succeeded && $failed == 0 ]]
}

full_cycle_from_config() {
    local config=$1 CYCLE_DRAFT=
    [[ $config == /* ]] || config="$INVOCATION_DIR/$config"
    check_current_project || return 1
    if ! cycle_preflight "$config"; then printf '%s\n' "$MESSAGE" >&2; release_resources; return 1; fi
    full_cycle_execute
}

reads_preparation_menu() {
    local config choice CYCLE_DRAFT= mode tool metadata rules education threads minimum
    local -a sources=()
    draw_window
    line 10 'ПОЛНЫЙ ЦИКЛ — подготовка прочтений'
    line 12 'FastQC → Analyzer → обработка при необходимости → QC → сравнение.'
    line 14 '[1] Настроить для текущих целевых FASTQ'
    line 15 '[2] Готовый JSON настроек (включая SRA и ручной план)'
    line 17 'Сборка генома и PDF в этот маршрут не входят.'
    line 22 '[0] Назад'
    read_input 'Выбор: ' || return
    case "$INPUT" in
        0) return ;;
        2) read_input 'Путь к JSON настроек: ' || return; config=$INPUT; [[ -n $config ]] || return 0; [[ $config == /* ]] || config="$INVOCATION_DIR/$config" ;;
        1)
            collect_targets || { window_notice 'ПОДГОТОВКА ПРОЧТЕНИЙ' "$MESSAGE"; pause_screen; return; }
            sources=("${FASTQ_FILES[@]}")
            (( ${#sources[@]}==1 || ${#sources[@]}==2 )) || { MESSAGE='Выберите один SE-файл или одну пару.'; return; }
            read_input 'Режим [1] SE [2] PE: ' || return
            case "$INPUT" in 1) mode=se ;; 2) mode=pe ;; *) return ;; esac
            if [[ $mode == pe ]]; then
                (( ${#sources[@]}==2 )) || return
                line 12 "[1] R1: ${sources[0]##*/}"; line 13 "[2] R1: ${sources[1]##*/}"
                read_input 'Файл R1: ' || return
                case "$INPUT" in 1) ;; 2) sources=("${sources[1]}" "${sources[0]}") ;; *) return ;; esac
            else (( ${#sources[@]}==1 )) || { MESSAGE='Для SE выберите ровно один файл.'; return; }; fi
            line 12 '[1] fastp [2] Trimmomatic [3] Trim Galore'
            line 13 '[4] Cutadapt [5] BBDuk [6] sickle-trim'
            read_input 'Программа: ' || return
            case "$INPUT" in 1) tool=fastp ;; 2) tool=trimmomatic ;; 3) tool=trim-galore ;; 4) tool=cutadapt ;; 5) tool=bbduk ;; 6) tool=sickle-trim ;; *) return ;; esac
            read_input 'JSON метаданных (Enter — неизвестны): ' || return; metadata=$INPUT
            read_input 'JSON правил (Enter — стандартные): ' || return; rules=$INPUT
            read_input 'Потоки 1–8 (Enter — 2): ' || return; threads=${INPUT:-2}
            read_input 'MINLEN (Enter — не назначать): ' || return; minimum=$INPUT
            read_input 'Учебный режим [0] off [1] suggest_only [2] quality_q20: ' || return
            case "${INPUT:-1}" in 0) education=off ;; 1) education=suggest_only ;; 2) education=run_selected ;; *) return ;; esac
            ensure_project_dir logs || return
            config=$(mktemp "$CURRENT_PROJECT/logs/cycle-config-XXXXXX.json") || return
            LOG_FILE="$config.log"
            window_notice 'ПОДГОТОВКА ПРОЧТЕНИЙ' 'Подготовка настроек…'
            init_app_home && find_analyzer_python || { MESSAGE='Сначала выполните установку Python + Analyzer.'; return; }
            analyzer_python - "$config" "$INVOCATION_DIR" "$mode" "$tool" "$metadata" "$rules" "$threads" "$minimum" "$education" "${sources[@]}" 2>> "$LOG_FILE" <<'PY'
import json,sys
from pathlib import Path
dest,base,mode,tool,md,rules,threads,minimum,education,*reads=sys.argv[1:]
x={'schema_version':'1.0.0','source':'fastq','mode':mode,'roles':dict(zip(['SE'] if mode=='se' else ['R1','R2'],reads)),
   'trimmer':tool,'metadata':str((Path(base)/md).resolve()) if md else {},'education_policy':education,
   'education_profiles':['quality_q20'] if education=='run_selected' else [],'max_experiments':1,
   'resources':{'threads':int(threads),'memory_mb':1024},'parameters':{'minimum_length':int(minimum)} if minimum else {}}
if rules: x['config']=str((Path(base)/rules).resolve())
Path(dest).write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
PY
            if [[ $? != 0 ]]; then
                window_notice 'ПОДГОТОВКА ПРОЧТЕНИЙ' 'Не удалось записать настройки.' "$(tail -n 1 -- "$config.log")"
                pause_screen; return 1
            fi ;;
        *) return ;;
    esac
    local setup_log
    ensure_project_dir logs || return 1
    setup_log=$(mktemp "$CURRENT_PROJECT/logs/reads-setup-XXXXXX.log") || return 1
    MESSAGE=
    window_notice 'ПОДГОТОВКА ПРОЧТЕНИЙ' 'Проверка программ и настроек…'
    if ! cycle_preflight "$config" > "$setup_log" 2>&1; then
        window_notice 'ПОДГОТОВКА ПРОЧТЕНИЙ' "${MESSAGE:-Ошибка подготовки.}" "$(tail -n 1 -- "$setup_log")" "Журнал: ${setup_log#"$CURRENT_PROJECT/"}"
        release_resources; pause_screen; return
    fi
    draw_window
    line 10 'ПЛАН ГОТОВ — до старта можно отменить'
    line 12 "Программа: $(json_get "$CYCLE_DRAFT" trimmer); режим: $(json_get "$CYCLE_DRAFT" input.mode)"
    line 13 "Политика: $(json_get "$CYCLE_DRAFT" parameter_mode); учебная: $(json_get "$CYCLE_DRAFT" education.policy)"
    line 14 "План: $CYCLE_DRAFT"
    line 16 'Основная обработка — только при готовых разрешённых операциях.'
    line 18 '[1] Запустить   [0] Отмена'
    read_input 'Действие: ' || return
    [[ $INPUT == 1 ]] || return
    cycle_run_screen full_cycle_execute || :
    pause_screen
}

compare_menu() {
    local before after bs ats step= directory rc=0
    draw_window; line 10 'СРАВНЕНИЕ ГОТОВЫХ АНАЛИЗОВ'
    read_input 'JSON исходного анализа (0 — назад): ' || return; before=$INPUT; [[ $before != 0 ]] || return
    read_input 'JSON второго анализа: ' || return; after=$INPUT
    read_input 'Точный counts.json до (Enter — нет): ' || return; bs=$INPUT
    read_input 'Точный counts.json после (Enter — нет): ' || return; ats=$INPUT
    read_input 'ID связующего шага истории (Enter — описательное сравнение): ' || return; step=$INPUT
    local -a args=()
    [[ $before == /* ]] || before="$INVOCATION_DIR/$before"
    [[ $after == /* ]] || after="$INVOCATION_DIR/$after"
    [[ -z $bs || $bs == /* ]] || bs="$INVOCATION_DIR/$bs"
    [[ -z $ats || $ats == /* ]] || ats="$INVOCATION_DIR/$ats"
    [[ -z $bs ]] || args+=(--before-stats "$bs")
    [[ -z $ats ]] || args+=(--after-stats "$ats")
    [[ -z $step ]] || args+=(--processing-step "$step")
    if start_project_operation compare; then
        directory="$CURRENT_PROJECT/runs/$(history_bridge get --field run_id)/comparison"
        mkdir -p -- "$directory" || return
        cycle_call compare --context "$HISTORY_CONTEXT" --before "$before" --after "$after" "${args[@]}" --output "$directory/comparison.json" >> "$LOG_FILE" 2>&1; rc=$?
        if (( rc==0 )); then show_analyzer_text "$directory/comparison.txt"; MESSAGE="Сравнение сохранено: $directory"
        else MESSAGE='Ошибка сравнения; см. журнал.'; fi
    fi
    finish_project_operation
}
