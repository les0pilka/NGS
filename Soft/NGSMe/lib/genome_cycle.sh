# Full-cycle v2. All prompts run before the project lock and the first QC job.
genome_call() { analyzer_python -m ngsme_history.genome_cycle "$@"; }

genome_resume_list() {
    local LOG_FILE=/dev/null
    check_current_project && find_analyzer_python || { printf '%s\n' "${MESSAGE:-Проект недоступен.}" >&2; return 1; }
    analyzer_python -m ngsme_history.resume list --project "$CURRENT_PROJECT" "$@"
}

genome_resume_preflight() {
    local requested=$1 setup=$2
    LOG_FILE="$setup/preflight.log"
    find_analyzer_python || return 1
    CYCLE_DRAFT="$setup/genome-plan.json"
    analyzer_python -m ngsme_history.resume prepare --project "$CURRENT_PROJECT" \
        --run-id "$requested" --output "$CYCLE_DRAFT" || return 1
    # Pin even "latest" to the exact attempt shown in this preview. The
    # history bridge validates that attempt again under the project lock.
    CYCLE_RESUME_ID=$(json_get "$CYCLE_DRAFT" resume_from) || return 1
    if [[ -z $CYCLE_RESUME_ID || $CYCLE_RESUME_ID == latest ||
          $requested != latest && $CYCLE_RESUME_ID != "$requested" ]]; then
        MESSAGE='План продолжения не соответствует выбранному запуску.'
        return 1
    fi
    genome_call preview --config "$CYCLE_DRAFT" || return 1
    printf 'План: %s\n' "$CYCLE_DRAFT"
}

genome_resume_menu() {
    local listing number id details choice
    local -a ids=()
    init_app_home || return 1
    listing=$(mktemp -- "$APP_HOME/logs/resume-list-XXXXXX.log") || return 1
    window_notice 'ПРОДОЛЖИТЬ ПОЛНЫЙ ЦИКЛ' 'Проверка истории проекта…'
    if ! genome_resume_list > "$listing" 2>&1; then
        window_notice 'ПРОДОЛЖИТЬ ПОЛНЫЙ ЦИКЛ' "$(tail -n 1 -- "$listing")"
        pause_screen
        return 1
    fi
    # Keep numbers and IDs from a single snapshot, even if another operation
    # completes while the user is choosing a run.
    while read -r number id details; do
        [[ $number == "$((${#ids[@]}+1))." && -n $id ]] && ids+=("$id")
    done < "$listing"
    if (( ! ${#ids[@]} )); then
        window_notice 'ПРОДОЛЖИТЬ ПОЛНЫЙ ЦИКЛ' "$(< "$listing")"
        pause_screen
        return 0
    fi
    while :; do
        if (( FULLSCREEN )); then
            window_document 'ПРОДОЛЖИТЬ ПОЛНЫЙ ЦИКЛ' "$listing" 'Номер запуска   [0] Назад' '^[0-9]+$' || return 1
        else
            cat -- "$listing"
            read_input 'Номер запуска (0 — назад): ' || return 1
        fi
        [[ $INPUT != 0 ]] || return 0
        if [[ $INPUT =~ ^[1-9][0-9]{0,8}$ ]] && (( INPUT <= ${#ids[@]} )); then
            choice=${ids[INPUT-1]}
            genome_from_config '' 1 "$choice"
            return $?
        fi
    done
}

project_report() {
    local mode=$1 style=${2:-} run=${3:-}
    local -a args=(--project "$CURRENT_PROJECT" --mode "$mode")
    [[ -z $style ]] || args+=(--style "$style")
    [[ -z $run ]] || args+=(--run-id "$run")
    analyzer_python -m ngsme_history.project_reports "${args[@]}"
}

project_report_menu() {
    local mode style LOG_FILE
    draw_window
    line 10 'КУРСОВОЙ ОТЧЁТ ПО ИСТОРИИ ПРОЕКТА'
    line 12 '[1] Краткий'
    line 13 '[2] Полный'
    line "$((HEIGHT-2))" '[0] Назад'
    read_input 'Режим: ' || return
    case "$INPUT" in 1) mode=brief ;; 2) mode=full ;; *) return ;; esac
    read_input 'Файл оформления JSON (Enter — формат проекта или базовый): ' || return
    style=$INPUT
    [[ -z $style || $style == /* ]] || style="$INVOCATION_DIR/$style"
    ensure_project_dir logs || return 1
    LOG_FILE=$(mktemp "$CURRENT_PROJECT/logs/report-XXXXXX.log") || return 1
    window_notice 'КУРСОВОЙ ОТЧЁТ' 'Подготовка документов по истории проекта…'
    if find_analyzer_python; then
        if project_report "$mode" "$style" > "$LOG_FILE.paths" 2>> "$LOG_FILE"; then
            MESSAGE='Сохранены PDF, DOCX и журнал команд.'
            if (( FULLSCREEN )); then
                window_document "$MESSAGE" "$LOG_FILE.paths" '[Enter] В меню проекта' '^0?$'
                return
            fi
            cat -- "$LOG_FILE.paths"
        else MESSAGE='Не удалось сформировать отчёт.'; fi
    fi
    window_notice 'КУРСОВОЙ ОТЧЁТ' "$MESSAGE" "Журнал: ${LOG_FILE#"$CURRENT_PROJECT/"}"
    pause_screen
}

genome_preflight() {
    local config=$1 setup=$2 tool mapper caller package i index command version saved_status cached bqsr
    local -a rows=() quality_tools=(qualimap picard multiqc)
    LOG_FILE="$setup/preflight.log"; WORK_DIR=$setup
    init_app_home && find_conda && find_analyzer_python && collect_environments >> "$LOG_FILE" 2>&1 || return 1
    tool=$(json_get "$config" trimmer) && caller=$(json_get "$config" caller) || return 1
    mapper=$(genome_call effective-mapper --config "$config" 2> "$setup/plan-errors.log") || {
        cat "$setup/plan-errors.log" >&2; return 1; }
    trimmer_info "$tool" || return 1
    bqsr=$(genome_call effective-bqsr --config "$config" --project "$CURRENT_PROJECT") || return 1
    [[ $bqsr == skip ]] || quality_tools+=(gatk4)
    for package in fastqc "$tool" "$mapper" samtools "$caller" "${quality_tools[@]}"; do
        index=-1
        for i in "${!PACKAGES[@]}"; do
            if [[ ${PACKAGES[i]} == "$package" || $package == bbduk && ${PACKAGES[i]} == bbmap ]]; then index=$i; break; fi
        done
        (( index >= 0 )) || { MESSAGE="Неизвестная программа: $package"; return 1; }
        # Reuse the verified inventory, but probe the selected executable again.
        cached=
        if [[ -f $APP_HOME/tools.tsv ]]; then
            while IFS=$'\t' read -r i saved_status command; do
                if [[ $i == "${PACKAGES[index]}" ]]; then cached=$command; break; fi
            done < "$APP_HOME/tools.tsv"
        fi
        if [[ -n $cached && -d $cached ]] && version=$(check_tool "${PACKAGES[index]}" "$cached" 2>> "$LOG_FILE"); then
            PREFIXES[index]=$cached
        elif find_tool "$index" >> "$LOG_FILE" 2>&1; then
            version=$(check_tool "${PACKAGES[index]}" "${PREFIXES[index]}" 2>> "$LOG_FILE") || return 1
        else MESSAGE="Не найдена программа ${NAMES[index]}. Выполните «Установка софта»."; return 1; fi
        if [[ $package == "$tool" ]]; then command=$TRIM_COMMAND
        elif [[ $package == "$mapper" ]]; then mapping_executable "$package" "${PREFIXES[index]}"; command=$MAP_COMMAND
        elif [[ $package == gatk4 ]]; then command=gatk
        else command=$package; fi
        rows+=("$package" "${PREFIXES[index]}" "$command" "$version")
    done
    analyzer_python - "$setup/tools.json" "${rows[@]}" <<'PY' || return 1
import json,sys
from pathlib import Path
values=sys.argv[2:]
tools={name:dict(prefix=prefix,command=cmd,executable=str(Path(prefix)/'bin'/cmd),version=version.strip()[:10000])
       for name,prefix,cmd,version in zip(*[iter(values)]*4)}
Path(sys.argv[1]).write_text(json.dumps(tools,ensure_ascii=False),encoding='utf-8')
PY
    CYCLE_DRAFT="$setup/genome-plan.json"
    genome_call freeze --config "$config" --project "$CURRENT_PROJECT" --tools "$setup/tools.json" \
        --conda "$CONDA_BIN" --output "$CYCLE_DRAFT" 2> "$setup/plan-errors.log" || {
        cat "$setup/plan-errors.log" >&2; cat "$setup/plan-errors.log" >> "$LOG_FILE"; return 1; }
    genome_call preview --config "$CYCLE_DRAFT" || return 1
    printf 'План: %s\n' "$CYCLE_DRAFT"
    WORK_DIR=
}

genome_qc_lane() {
    local -x NGSME_MONITOR_PHASE=raw
    local i=$1 baseline status
    CYCLE_RUN_DIR=$(genome_call lane --context "$HISTORY_CONTEXT" --index "$i") || return 1
    if [[ $CYCLE_RUN_DIR == RESUMED ]]; then
        printf 'Дорожка %d уже обработана. Используются проверенные результаты предыдущего запуска.\n' "$((i+1))"
        return 0
    fi
    baseline="$CYCLE_RUN_DIR/baseline"
    mkdir -p -- "$baseline" || return 1
    cycle_call manifest --context "$HISTORY_CONTEXT" --source --output "$baseline/dataset.json" >> "$LOG_FILE" 2>&1 &&
        cycle_call count --context "$HISTORY_CONTEXT" --manifest "$baseline/dataset.json" --output "$baseline/counts.json" >> "$LOG_FILE" 2>&1 &&
        cycle_qc_analysis "$baseline/dataset.json" "$baseline" baseline &&
        cycle_call decide --context "$HISTORY_CONTEXT" --output "$CYCLE_RUN_DIR/resolution.json" >> "$LOG_FILE" 2>&1 || return 1
    status=$(json_get "$CYCLE_RUN_DIR/resolution.json" status) || return 1
    if [[ $status == run ]]; then
        cycle_processing_branch "$baseline/dataset.json" "$CYCLE_RUN_DIR/resolution.json" "$CYCLE_RUN_DIR/main" || return 1
    elif [[ $status != skip ]]; then
        MESSAGE=$(json_get "$CYCLE_RUN_DIR/resolution.json" reasons); printf '%s\n' "$MESSAGE" >&2; return 1
    fi
    genome_call select --context "$HISTORY_CONTEXT" || return 1
}

genome_execute() {
    local MONITOR_PID=
    local -x NGSME_MONITOR_DIR= NGSME_MONITOR_RUN= NGSME_MONITOR_PHASE=
    local GENOME_ACTIVE=1 CYCLE_ACTIVE=1 CYCLE_RUN_DIR CYCLE_ANALYSIS CYCLE_TOOL NGSME_THREADS NGSME_MEMORY_MB
    local i count=0 rc=0 root cause= plan=$CYCLE_DRAFT CONDA_BIN=$CONDA_BIN PYTHON_BIN=$PYTHON_BIN
    local -a PREFIXES=("${PREFIXES[@]}")
    start_project_operation full-cycle "${CYCLE_RESUME_ID:-}" || { printf '%s\n' "$MESSAGE" >&2; release_resources; return 1; }
    root=$(cycle_get genome_root) || { history_bridge close >> "$LOG_FILE" 2>&1; HISTORY_CONTEXT=; release_resources; return 3; }
    trap cycle_cancel INT TERM
    monitor_start "$root" || { monitor_start_failed; return 3; }
    [[ -z ${CYCLE_RESUME_ID:-} ]] || plan="$root/genome-plan.json"
    CYCLE_TOOL=$(json_get "$plan" trimmer) &&
        NGSME_THREADS=$(json_get "$plan" qc.resources.threads) &&
        NGSME_MEMORY_MB=$(json_get "$plan" qc.resources.memory_mb) &&
        count=$(genome_call length --config "$plan") || rc=3
    if [[ -n ${CYCLE_RESUME_ID:-} ]] && (( rc == 0 )); then
        # Ordinary preflight discovers these for new runs. Restore the saved
        # environment only from the copy accepted under the project lock.
        PYTHON_BIN=$ANALYZER_PYTHON
        trimmer_info "$CYCLE_TOOL" &&
            CONDA_BIN=$(json_get "$plan" conda) &&
            PREFIXES[1]=$(json_get "$plan" tools.fastqc.prefix) &&
            PREFIXES[TRIM_TOOL_INDEX]=$(json_get "$plan" "tools.$CYCLE_TOOL.prefix") || rc=3
    fi
    for ((i=0;i<count && rc==0;i++)); do
        if [[ -n ${CYCLE_RESUME_ID:-} ]]; then
            printf '\nПроверка сохранённой подготовки дорожки %d/%d\n' "$((i+1))" "$count"
        else
            printf '\nFastQC и подготовка прочтений: %d/%d\n' "$((i+1))" "$count"
        fi
        genome_qc_lane "$i" || rc=$?
    done
    if (( rc==0 )); then
        if [[ -n ${CYCLE_RESUME_ID:-} ]]; then
            printf '\nПродолжение с проверенных результатов. Журнал: %s\n' "$LOG_FILE"
        else
            printf '\nКартирование, параллельное объединение BAM и коллинг. Журнал: %s\n' "$LOG_FILE"
        fi
        setsid "$ANALYZER_PYTHON" -I -m ngsme_history.monitor_exec orchestrator \
            "$ANALYZER_PYTHON" -I -m ngsme_history.genome_cycle finish --context "$HISTORY_CONTEXT" \
            < /dev/null > >(tee -a "$LOG_FILE") 2>&1 &
        CYCLE_CHILD=$!
        wait "$CYCLE_CHILD"; rc=$?; CYCLE_CHILD=
    fi
    if (( rc!=0 )); then
        local -a cancelled=()
        if (( rc==130 || rc==143 )); then cancelled=(--cancelled); fi
        cycle_call abort --context "$HISTORY_CONTEXT" "${cancelled[@]}" --reason "${MESSAGE:-Полный цикл остановлен}" >> "$LOG_FILE" 2>&1 || :
        cause=$(cycle_get genome_stop_reason 2>> "$LOG_FILE") || cause=
    fi
    monitor_finish || rc=3
    history_bridge close >> "$LOG_FILE" 2>&1 || rc=3
    HISTORY_CONTEXT=
    if (( rc==0 )); then MESSAGE="Полный цикл завершён. BAM, VCF и отчёты: $CURRENT_PROJECT/Results/${root##*/}"
    else MESSAGE="${cause:-Полный цикл остановлен.} Подробности: $LOG_FILE"; fi
    printf '%s\n' "$MESSAGE"
    release_resources
    trap 'exit 130' INT; trap 'exit 143' TERM
    if (( rc==0 )) && [[ -n ${CYCLE_PDF_MODE:-} ]]; then
        printf 'Формирование отчёта PDF и DOCX…\n'
        project_report "$CYCLE_PDF_MODE" "${CYCLE_PDF_STYLE:-}" "${root##*/}" || {
            MESSAGE="Цикл завершён. Ошибка создания отчёта, исходные результаты сохранены в $root"
            printf '%s\n' "$MESSAGE" >&2
            return 3
        }
    fi
    return "$rc"
}

genome_from_config() {
    local config=$1 interactive=${2:-0} CYCLE_DRAFT= setup CYCLE_PDF_MODE=${CYCLE_PDF_MODE:-both}
    local framed=$((interactive && FULLSCREEN)) rc=0 reply prepare=genome_preflight CYCLE_RESUME_ID=
    local title='ПЛАН ПОЛНОГО ЦИКЛА — выбор отчёта и запуск'
    if [[ -n ${3:-} ]]; then
        prepare=genome_resume_preflight
        config=$3
        title='ПРОДОЛЖИТЬ ПОЛНЫЙ ЦИКЛ? Выберите отчёт для запуска'
    fi
    check_current_project && ensure_project_dir logs || return 1
    MESSAGE=
    setup=$(mktemp -d "$CURRENT_PROJECT/logs/genome-setup-XXXXXX") || return 1
    if (( framed )); then
        window_notice 'ПОЛНЫЙ ЦИКЛ — подготовка' 'Проверка программ, исходных файлов и настроек…'
        "$prepare" "$config" "$setup" > "$setup/preview.txt" 2> "$setup/setup-errors.log" || rc=$?
    else
        "$prepare" "$config" "$setup" || rc=$?
    fi
    if (( rc )); then
        if (( framed )); then
            MESSAGE=${MESSAGE:-$(tail -n 1 -- "$setup/setup-errors.log")}
            window_notice 'ПОЛНЫЙ ЦИКЛ — подготовка' "${MESSAGE:-Ошибка подготовки плана.}" "Журналы: ${setup#"$CURRENT_PROJECT/"}"
            pause_screen
        else printf '%s\n' "${MESSAGE:-Ошибка подготовки. См. $setup}" >&2; fi
        release_resources
        return "$rc"
    fi
    if (( interactive )); then
        if (( framed )); then
            window_document "$title" "$setup/preview.txt" \
                '[1] Оба   [2] Краткий   [3] Полный   [0] Отмена' '^[0123]$' || return 1
            reply=$INPUT
        else
            [[ -z $CYCLE_RESUME_ID ]] || printf '\nПродолжить полный цикл с запуска %s?\n' "$CYCLE_RESUME_ID"
            printf '\nОтчёт в PDF и DOCX. [1] Краткий и полный   [2] Краткий   [3] Полный   [0] Отмена\n'
            read -r reply || return 1
        fi
        case "$reply" in 1) ;; 2) CYCLE_PDF_MODE=brief ;; 3) CYCLE_PDF_MODE=full ;; *) MESSAGE='Запуск отменён'; return 0 ;; esac
    fi
    if [[ -n ${CYCLE_PDF_MODE:-} ]]; then
        local -a check_style=(--project "$CURRENT_PROJECT" --check-style)
        [[ -z ${CYCLE_PDF_STYLE:-} ]] || check_style+=(--style "$CYCLE_PDF_STYLE")
        if (( framed )); then
            window_notice 'ПОЛНЫЙ ЦИКЛ — подготовка' 'Проверка оформления отчёта…'
            if ! analyzer_python -m ngsme_history.pdf_report "${check_style[@]}" >/dev/null 2>> "$setup/setup-errors.log"; then
                window_notice 'ПОЛНЫЙ ЦИКЛ — подготовка' 'Не удалось подготовить отчёт.' "$(tail -n 1 -- "$setup/setup-errors.log")"
                pause_screen; return 3
            fi
        else
            analyzer_python -m ngsme_history.pdf_report "${check_style[@]}" >/dev/null || return 3
            printf 'Отчёт после завершения: %s\n' "$CYCLE_PDF_MODE"
        fi
    fi
    if (( interactive )); then
        cycle_run_screen genome_execute || rc=$?
        pause_screen
        return "$rc"
    fi
    genome_execute
}

full_cycle_menu() {
    local config action rc=0 CYCLE_PDF_MODE= CYCLE_PDF_STYLE=
    draw_window
    line 10 'ПОЛНЫЙ ЦИКЛ — FASTQ → BAM → VCF'
    line 12 '[1] Настроить полный цикл для всех исходников в FastQ'
    line 13 '[2] Запустить полный цикл по JSON настроек'
    line 14 '[3] Только подготовка прочтений (включая SRA)'
    line 15 '[4] Продолжить прерванный полный цикл'
    line "$((HEIGHT-2))" '[0] Назад'
    read_input 'Выбор: ' || return
    action=$INPUT
    MESSAGE=
    case "$action" in
        3) reads_preparation_menu; return ;;
        4) genome_resume_menu; return ;;
        1|2) ;;
        *) return ;;
    esac
    if [[ $action == 1 ]]; then
        ensure_project_dir logs && init_app_home || return 1
        config=$(mktemp "$CURRENT_PROJECT/logs/genome-config-XXXXXX.json") || return 1
        LOG_FILE="$config.log"
        local -a wizard=(wizard --project "$CURRENT_PROJECT" --invocation "$INVOCATION_DIR" --output "$config")
        window_notice 'ПОЛНЫЙ ЦИКЛ — подготовка' 'Открытие мастера настройки…'
        if find_analyzer_python; then
            if (( FULLSCREEN )); then genome_call "${wizard[@]}" --window 2>> "$LOG_FILE" || rc=$?
            else genome_call "${wizard[@]}" || rc=$?; fi
        else rc=1; fi
        if (( rc )); then
            if (( rc == 130 )); then MESSAGE='Настройка отменена.'; return 0; fi
            window_notice 'ПОЛНЫЙ ЦИКЛ — подготовка' "${MESSAGE:-Ошибка настройки.}" "$(tail -n 1 -- "$LOG_FILE")" "Журнал: ${LOG_FILE#"$CURRENT_PROJECT/"}"
            pause_screen; return "$rc"
        fi
    else
        window_notice 'ПОЛНЫЙ ЦИКЛ — настройки из JSON' 'Введите путь к файлу настроек. Пустая строка — вернуться.'
        read_input 'Путь к JSON настроек: ' || return
        config=$INPUT
        [[ -n $config ]] || return 0
        [[ $config == /* ]] || config="$INVOCATION_DIR/$config"
    fi
    genome_from_config "$config" 1
}
