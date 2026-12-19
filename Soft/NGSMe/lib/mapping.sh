# Manual mapping only. This module does not alter the full-cycle route.
MAP_PID= MAP_COMMAND= MAP_DIRECTORY= MAP_INDEX= MAP_TOOL=
MAP_MODE_NOTICE= MAP_REFERENCE= MAP_ORGANISM= MAP_ASSEMBLY= MAP_METADATA_WARNINGS=
MAP_UI_PID= MAP_UI_CANCEL=0 MAP_UI_EXIT=0 MAP_UI_DIRECTORY=
MAP_PENDING_SIGNAL=0

# These files are display-only state from the isolated Bash worker. No file is
# sourced or evaluated; the worker's exit status remains authoritative.
mapping_activity() {
    local label=$1 name value
    [[ -n ${NGSME_MAPPING_UI_DIR:-} ]] || return 0
    for name in phase log directory; do
        case "$name" in phase) value=$label ;; log) value=${LOG_FILE:-} ;; directory) value=${MAP_DIRECTORY:-} ;; esac
        printf '%s\n' "$value" > "$NGSME_MAPPING_UI_DIR/$name.tmp" &&
            mv -f -- "$NGSME_MAPPING_UI_DIR/$name.tmp" "$NGSME_MAPPING_UI_DIR/$name"
    done
}

mapping_ui_cancel() {
    (( MAP_UI_CANCEL == 0 )) || return 0
    MAP_UI_CANCEL=1
    if [[ -n $MAP_UI_PID ]]; then
        # TERM reaches foreground preparation too. The worker then stops its
        # separate mapper group and commits the existing cancelled history.
        kill -TERM -- "-$MAP_UI_PID" 2>/dev/null || kill -TERM "$MAP_UI_PID" 2>/dev/null || :
    fi
}

mapping_ui_signal() {
    MAP_UI_EXIT=$1
    mapping_ui_cancel
}

mapping_ui_launch() {
    export NGSME_MAPPING_UI_DIR="$MAP_UI_DIRECTORY"
    exec setsid --wait bash "$NGSME_ROOT/ngsme.sh" \
        --map --project "${CURRENT_PROJECT##*/}" --config "$1"
}

mapping_print_report() {
    # Keep the stored report intact and skip an already displayed console line.
    if [[ -n ${2:-} ]]; then grep -Fvx -- "$2" "$1" || :
    else cat -- "$1"; fi
}

mapping_draw_jobs() {
    local tick=$1 elapsed=$2 phase=$3 row index start status seconds label detail mark page_size first_row=14 warning=
    local -a jobs=() rows=() WINDOW_ROWS frames=('|' '/' '-' '\')
    [[ -s $MAP_UI_DIRECTORY/jobs.tsv ]] || return 1
    mapfile -t jobs < "$MAP_UI_DIRECTORY/jobs.tsv"
    [[ ! -s $MAP_UI_DIRECTORY/memory-warning ]] || warning=$(< "$MAP_UI_DIRECTORY/memory-warning")
    if (( FULLSCREEN )) && [[ -n $warning ]]; then
        # Keep the current warning above all pages, leaving at least one job row.
        window_wrap "$warning"
        for row in "${WINDOW_ROWS[@]}"; do
            (( first_row < MAP_UI_LOG_ROW-1 )) || break
            [[ $warning == "${MAP_UI_WARNING:-}" ]] || line "$first_row" "$row"
            first_row=$((first_row+1))
        done
    elif [[ ! -t 1 && -n $warning && $warning != "${MAP_UI_WARNING:-}" ]]; then
        printf '%s\n' "$warning"
    fi
    MAP_UI_WARNING=$warning
    page_size=$((MAP_UI_LOG_ROW-first_row))
    (( page_size > 0 )) || page_size=1
    if (( ! FULLSCREEN )) && [[ ! -t 1 ]] && (( tick % 16 != 0 )); then return 0; fi
    if (( ! FULLSCREEN )) && [[ -t 1 ]]; then
        printf '\033[H\033[2J%s | %s с\n' "$phase" "$elapsed"
        [[ -z $warning ]] || printf '%s\n' "$warning"
    fi
    for index in "${!jobs[@]}"; do
        IFS=$'\t' read -r status seconds label detail <<< "${jobs[index]}"
        case "$status" in
            succeeded) mark='OK'; detail='Выполнено' ;;
            failed) mark='!'; detail='Ошибка' ;;
            cancelled) mark='X'; detail='Отменено' ;;
            pending) mark='.'; detail='Ожидает' ;;
            *) mark=${frames[(tick+index)%4]} ;;
        esac
        if (( FULLSCREEN )); then
            window_wrap "[$mark] $label | ${seconds} с | $detail"
            rows+=("${WINDOW_ROWS[@]}")
        else printf '[%s] %s | %s с | %s\n' "$mark" "$label" "$seconds" "$detail"; fi
    done
    if (( FULLSCREEN )); then
        (( MAP_UI_PAGE*page_size < ${#rows[@]} )) || MAP_UI_PAGE=0
        start=$((MAP_UI_PAGE*page_size))
        line 12 "$phase | Прошло: ${elapsed} с"
        line 13 "Файлы / пары: ${#jobs[@]} | Страница $((MAP_UI_PAGE+1))/$(((${#rows[@]}+page_size-1)/page_size))  [>] [<]"
        for ((row=0;row<page_size;row++)); do line "$((first_row+row))" "${rows[start+row]:-}"; done
    fi
    return 0
}

mapping_run_interactive() {
    local config=$1 key rc tick=0 elapsed phase='Подготовка к запуску' last_phase= start=$SECONDS
    local old_int old_term row text MAP_UI_PAGE=0 MAP_UI_LOG_ROW MAP_UI_WARNING= WINDOW_NEXT_ROW
    local -a frames=('|' '/' '-' '\') WINDOW_ROWS
    command -v setsid >/dev/null || { MESSAGE='Для картирования нужен setsid (util-linux).'; return 1; }
    ensure_project_dir logs || return 1
    MAP_UI_DIRECTORY=$(mktemp -d "$CURRENT_PROJECT/logs/mapping-ui-$(date '+%Y%m%d-%H%M%S')-XXXXXX") || return 1
    MAP_UI_PID= MAP_UI_CANCEL=0 MAP_UI_EXIT=0
    old_int=$(trap -p INT); old_term=$(trap -p TERM)
    trap 'mapping_ui_signal 130' INT
    trap 'mapping_ui_signal 143' TERM
    # Clear both the confirmation buttons and the echoed answer immediately.
    draw_window
    line 10 'КАРТИРОВАНИЕ — выполняется'
    line 12 "Проект: ${CURRENT_PROJECT##*/}"
    window_wrap "Журнал экрана: ${MAP_UI_DIRECTORY#"$CURRENT_PROJECT/"}/console.log"
    MAP_UI_LOG_ROW=$((HEIGHT-3-${#WINDOW_ROWS[@]}))
    for row in "${!WINDOW_ROWS[@]}"; do line "$((MAP_UI_LOG_ROW+row))" "${WINDOW_ROWS[row]}"; done
    line "$((HEIGHT-2))" '[Q] Остановить и вернуться | Ctrl+C — выход из NGSMe'
    line "$((HEIGHT-1))" ''
    mapping_ui_launch "$config" > "$MAP_UI_DIRECTORY/console.log" 2>&1 </dev/null &
    MAP_UI_PID=$!
    # A signal between installing the traps and starting the worker is not lost.
    if (( MAP_UI_CANCEL )); then MAP_UI_CANCEL=0; mapping_ui_cancel; fi
    while kill -0 "$MAP_UI_PID" 2>/dev/null; do
        [[ ! -f $MAP_UI_DIRECTORY/phase ]] || phase=$(< "$MAP_UI_DIRECTORY/phase")
        if (( MAP_UI_CANCEL )); then
            phase='Остановка процессов и сохранение истории...'
            (( MAP_UI_EXIT == 0 )) || phase='Остановка процессов перед выходом из NGSMe...'
        fi
        elapsed=$((SECONDS-start))
        if mapping_draw_jobs "$tick" "$elapsed" "$phase"; then :
        elif (( FULLSCREEN )); then
            line 14 "[${frames[tick%4]}] Прошло: ${elapsed} с"
            line 15 "$phase"
        elif [[ -t 1 ]]; then
            printf '\r\033[2K[%s] %s | %s с' "${frames[tick%4]}" "$phase" "$elapsed"
        elif [[ $phase != "$last_phase" ]] || (( tick % 80 == 0 )); then
            printf '[...] %s | %s с\n' "$phase" "$elapsed"
        fi
        last_phase=$phase; tick=$((tick+1))
        if [[ -t 0 ]]; then
            if IFS= read -r -s -n 1 -t 0.12 key; then
                case "$key" in q|Q) mapping_ui_cancel ;; '>') MAP_UI_PAGE=$((MAP_UI_PAGE+1)) ;; '<') (( MAP_UI_PAGE == 0 )) || MAP_UI_PAGE=$((MAP_UI_PAGE-1)) ;; esac
            fi
        else
            sleep 0.12
        fi
    done
    wait "$MAP_UI_PID"; rc=$?; MAP_UI_PID=
    trap - INT TERM
    # Only our own previous trap definitions are evaluated, never report data.
    [[ -z $old_int ]] || eval "$old_int"
    [[ -z $old_term ]] || eval "$old_term"
    LAST_LOG="$MAP_UI_DIRECTORY/console.log"
    if [[ -s $MAP_UI_DIRECTORY/log ]]; then LAST_LOG=$(< "$MAP_UI_DIRECTORY/log"); fi
    MAP_DIRECTORY=
    [[ ! -s $MAP_UI_DIRECTORY/directory ]] || MAP_DIRECTORY=$(< "$MAP_UI_DIRECTORY/directory")
    if (( MAP_UI_EXIT )); then
        # main's EXIT handler restores the terminal, clears the stale frame and
        # shows an explicit exit message. Q takes the return path below instead.
        exit "$MAP_UI_EXIT"
    fi
    if (( MAP_UI_CANCEL && (rc == 130 || rc == 143) )); then
        MESSAGE='Картирование отменено. Промежуточные файлы и журнал сохранены.'
        return 130
    fi
    if (( rc == 0 )); then MESSAGE="Картирование завершено: $MAP_DIRECTORY";
    else MESSAGE="Картирование не завершено (код $rc). Журнал: $LAST_LOG"; fi
    if (( FULLSCREEN )); then
        draw_window
        line 10 'КАРТИРОВАНИЕ — результат'
        if [[ -n $MAP_DIRECTORY && -f $MAP_DIRECTORY/mapping-report.txt ]]; then
            window_paragraphs 11 "$((HEIGHT-4))" "Журнал: $LAST_LOG"
            row=$WINDOW_NEXT_ROW
            while IFS= read -r text && (( row < HEIGHT-3 )); do
                window_wrap "$text"
                for text in "${WINDOW_ROWS[@]}"; do
                    (( row < HEIGHT-3 )) || break
                    line "$row" "$text"; row=$((row+1))
                done
            done < "$MAP_DIRECTORY/mapping-report.txt"
        else
            window_paragraphs 11 "$((HEIGHT-4))" "$MESSAGE" "Результаты: ${MAP_DIRECTORY:-см. журнал}" "Журнал: $LAST_LOG"
        fi
    else
        [[ ! -t 1 ]] || printf '\n'
        mapping_print_report "$MAP_UI_DIRECTORY/console.log" "$MAP_UI_WARNING"
    fi
    return "$rc"
}

mapping_executable() {
    local package=$1 prefix=$2
    case "$package" in
        graphmap) if [[ -x $prefix/bin/graphmap ]]; then MAP_COMMAND=graphmap; else MAP_COMMAND=graphmap2; fi ;;
        gem3-mapper) MAP_COMMAND=gem-mapper ;;
        dragmap) MAP_COMMAND=dragen-os ;;
        nextgenmap) MAP_COMMAND=ngm ;;
        *) MAP_COMMAND=$package ;;
    esac
}

mapping_probe() {
    local prefix=$1 command=$2 pattern=$3 output rc
    shift 3
    [[ -x $prefix/bin/$command ]] || return 1
    output=$(timeout --kill-after=5s 60s "$CONDA_BIN" run --no-capture-output --prefix "$prefix" "$prefix/bin/$command" "$@" </dev/null 2>&1); rc=$?
    printf '%s\n' "$output"
    # Several legacy programs return 1 for their usage banner. A recognizable
    # banner is required; missing libraries, signals and timeouts never pass.
    (( rc == 0 || rc == 1 )) && [[ $output =~ $pattern ]]
}

check_mapping_tool() {
    local package=$1 prefix=$2 banner rc
    mapping_executable "$package" "$prefix"
    case "$package" in
        graphmap)
            banner=$(mapping_probe "$prefix" "$MAP_COMMAND" 'GraphMap' align --help); rc=$?
            printf '%s\n' "$banner"
            (( rc == 0 )) || return "$rc"
            if [[ $banner == *'GraphMap Version: v0.6.5'* ]]; then
                printf 'Сборка GraphMap v0.6.5 (пакет 0.6.4) не прошла контроль точных совпадений в Ubuntu; используйте проверенную 0.5.2.\n'
                return 1
            fi ;;
        gem3-mapper) check_command "$prefix" gem-mapper --version && check_command "$prefix" gem-indexer --version ;;
        dragmap) check_command "$prefix" dragen-os --version ;;
        nextgenmap) mapping_probe "$prefix" ngm 'NextGenMap' ;;
        seqmap) mapping_probe "$prefix" seqmap 'SeqMap' ;;
        mapme)
            [[ -x $prefix/bin/mapme ]] || return 1
            if [[ -f $prefix.ngsme-owner ]]; then
                # A shared installation can contain a launcher from a different NGSMe release.
                if ! cmp -s -- "$prefix/bin/mapme" "$NGSME_ROOT/third_party/mapme/mapme-launch" ||
                   ! cmp -s -- "$prefix/libexec/mapme-$MAPME_VERSION" "$NGSME_ROOT/third_party/mapme/mapme-linux-x86_64"; then
                    printf 'Скрипт запуска или бинарник в %s отличается от комплекта MapMe %s.\n' "$prefix" "$MAPME_VERSION" >&2
                    return 1
                fi
            fi
            banner=$(timeout --kill-after=2s 15s "$prefix/bin/mapme" --version </dev/null) || return 1
            printf '%s\n' "$banner"
            [[ $banner == "mapme $MAPME_VERSION" ]] ;;
        bwa) mapping_probe "$prefix" bwa 'Version:' ;;
        hisat2|hisat-3n) check_command "$prefix" "$package" --version && check_command "$prefix" "$package-build" --version ;;
        samtools|minimap2) check_command "$prefix" "$package" --version ;;
        *) return 1 ;;
    esac
}

mapping_call() { analyzer_python -m ngsme_history.mapping "$@"; }

mapping_validate_config() {
    local config=$1 errors
    errors=$(mktemp "${LOG_FILE%/*}/mapping-config-error-XXXXXX.log") || return 1
    if MAP_TOOL=$(mapping_call config --config "$config" 2> "$errors"); then
        rm -f -- "$errors"
        return 0
    fi
    MESSAGE=$(< "$errors")
    MESSAGE=${MESSAGE:-'Некорректные настройки картирования.'}
    cat -- "$errors" >> "$LOG_FILE"
    rm -f -- "$errors"
    printf '%s\n' "$MESSAGE" >&2
    return 2
}

mapping_stop_child() {
    local n
    if [[ -n $MAP_PID ]]; then
        kill -TERM -- "-$MAP_PID" 2>/dev/null || kill -TERM "$MAP_PID" 2>/dev/null || :
        for ((n=0;n<25;n++)); do
            kill -0 -- "-$MAP_PID" 2>/dev/null || kill -0 "$MAP_PID" 2>/dev/null || break
            sleep 0.2
        done
        kill -KILL -- "-$MAP_PID" 2>/dev/null || kill -KILL "$MAP_PID" 2>/dev/null || :
        wait "$MAP_PID" 2>/dev/null || :
        MAP_PID=
    fi
}

mapping_signal() {
    local rc=$1
    trap '' INT TERM
    mapping_activity 'Остановка процессов и сохранение истории'
    mapping_stop_child
    if [[ -n $HISTORY_CONTEXT && -s $HISTORY_CONTEXT ]]; then
        if [[ -n $MAP_INDEX ]]; then
            mapping_call record --context "$HISTORY_CONTEXT" --index "$MAP_INDEX" --exit-code "$rc" >> "$LOG_FILE" 2>&1 || :
        fi
        mapping_call finish --context "$HISTORY_CONTEXT" --exit-code "$rc" --reason 'Остановлено пользователем' >> "$LOG_FILE" 2>&1 || :
        history_bridge close >> "$LOG_FILE" 2>&1 || :
        HISTORY_CONTEXT=
    fi
    mapping_activity 'Картирование остановлено'
    release_resources
    exit "$rc"
}

mapping_execute() {
    local config=$1 tool i idx=-1 version count n rc=0 directory
    local -a tool_rows=() fields=() indices=()
    command -v setsid >/dev/null || { MESSAGE='Для безопасной остановки нужен setsid (util-linux).'; return 1; }
    mapping_validate_config "$config" || return 2
    tool=$MAP_TOOL
    for i in "${!PACKAGES[@]}"; do [[ ${PACKAGES[i]} != "$tool" ]] || idx=$i; done
    (( idx >= 9 )) || return 2
    indices=("$idx"); [[ $tool == seqmap ]] || indices+=(18)
    for i in "${indices[@]}"; do
        mapping_activity "Проверка программы: ${NAMES[i]}"
        resolve_project_tool "$i" || return 1
        version=$(check_mapping_tool "${PACKAGES[i]}" "${PREFIXES[i]}" 2>&1) || return 1
        mapping_executable "${PACKAGES[i]}" "${PREFIXES[i]}"
        tool_rows+=("${PACKAGES[i]}" "${PREFIXES[i]}" "$MAP_COMMAND" "$version")
    done
    analyzer_python - "$WORK_DIR/mapping-tools.json" "${tool_rows[@]}" <<'PY' || return 1
import json,sys
from pathlib import Path
x=sys.argv[2:]
Path(sys.argv[1]).write_text(json.dumps({x[i]:dict(prefix=x[i+1],command=x[i+2],version=x[i+3]) for i in range(0,len(x),4)},ensure_ascii=False),encoding='utf-8')
PY
    progress 'Проверка FASTQ, пары, референса и подготовка отдельного каталога...'
    mapping_activity 'Проверка FASTQ и референса; подготовка входных файлов'
    MAP_DIRECTORY=$(mapping_call prepare --context "$HISTORY_CONTEXT" --config "$config" --tools "$WORK_DIR/mapping-tools.json" 2>> "$LOG_FILE") || return 3
    rm -f -- "$WORK_DIR/mapping-tools.json"
    printf 'Результаты: %s\n' "$MAP_DIRECTORY" >> "$LOG_FILE"
    count=$(analyzer_python -c 'import json,sys; print(len(json.load(open(sys.argv[1],encoding="utf-8"))["commands"]))' "$MAP_DIRECTORY/mapping-plan.json") || return 3
    for ((n=0;n<count;n++)); do
        mapping_call command --context "$HISTORY_CONTEXT" --index "$n" > "$WORK_DIR/mapping-command.bin" || return 3
        mapfile -d '' -t fields < "$WORK_DIR/mapping-command.bin"
        rm -f -- "$WORK_DIR/mapping-command.bin"
        (( ${#fields[@]} >= 6 )) || return 3
        fields+=(--conda "$CONDA_BIN")
        progress "Картирование: ${fields[4]} ($((n+1))/$count) — Ctrl+C для остановки"
        case "${fields[4]}" in
            map) mapping_activity "Картирование — этап $((n+1)) из $count" ;;
            index) mapping_activity "Построение индекса — этап $((n+1)) из $count" ;;
            *) mapping_activity "Обработка ${fields[4]} — этап $((n+1)) из $count" ;;
        esac
        printf '\nЭтап %s: ' "${fields[4]}" >> "$LOG_FILE"
        printf '%q ' "${fields[@]:5}" >> "$LOG_FILE"; printf '\n' >> "$LOG_FILE"
        if [[ $tool == mapme && ${fields[4]} == batch ]]; then
            printf 'Журнал выбора режима индекса MapMe: %s\n' "${fields[2]}" >> "$LOG_FILE"
        fi
        # A separate process group contains conda and every child of the mapper.
        # All paths and arguments originate from the validated frozen plan.
        MAP_INDEX=$n
        # Record the PID before a signal handler can run; this closes the small
        # interval between forking the mapper and assigning its process group.
        MAP_PENDING_SIGNAL=0
        trap 'MAP_PENDING_SIGNAL=130' INT
        trap 'MAP_PENDING_SIGNAL=143' TERM
        (
            cd -- "${fields[0]}" || exit 3
            set -o noclobber
            if [[ ${fields[4]} == batch && -z ${NGSME_MAPPING_UI_DIR:-} ]]; then
                # Only the actual worker can notify the CLI during execution.
                exec {warning_fd}>&2
                export NGSME_MAPPING_WARNING_FD=$warning_fd
            fi
            exec setsid --wait "${fields[@]:5}" > "${fields[2]}" 2> "${fields[3]}" </dev/null
        ) &
        MAP_PID=$!
        trap 'mapping_signal 130' INT
        trap 'mapping_signal 143' TERM
        (( MAP_PENDING_SIGNAL == 0 )) || mapping_signal "$MAP_PENDING_SIGNAL"
        wait "$MAP_PID"; rc=$?; MAP_PID=
        if (( rc != 0 )); then
            cat -- "${fields[3]}" >> "$LOG_FILE"
        fi
        mapping_call record --context "$HISTORY_CONTEXT" --index "$n" --exit-code "$rc" >> "$LOG_FILE" 2>&1; rc=$?
        MAP_INDEX=
        (( rc == 0 )) || { MESSAGE="Ошибка этапа ${fields[4]}; промежуточные файлы сохранены: $MAP_DIRECTORY"; return "$rc"; }
    done
}

mapping_from_config() {
    local config=$1 rc=0 final_rc warning=
    MAP_DIRECTORY= MAP_PID= MAP_INDEX=
    mapping_activity 'Подготовка окружения и истории проекта'
    trap 'mapping_signal 130' INT
    trap 'mapping_signal 143' TERM
    if ! start_project_operation mapping; then
        printf '%s\n' "$MESSAGE" >&2
        release_resources; return 1
    fi
    mapping_execute "$config"; rc=$?
    # Once the mapper has stopped, let the result/history transaction complete.
    # Ignored signals are also inherited by its Python writer.
    trap '' INT TERM
    mapping_activity 'Проверка результатов и сохранение истории'
    mapping_call finish --context "$HISTORY_CONTEXT" --exit-code "$rc" --reason "${MESSAGE:-}" >> "$LOG_FILE" 2>&1; final_rc=$?
    (( rc != 0 )) || rc=$final_rc
    if ! history_bridge close >> "$LOG_FILE" 2>&1; then rc=3; MESSAGE='Не удалось завершить запись истории; см. журнал.'; fi
    HISTORY_CONTEXT=
    rm -f -- "$WORK_DIR/mapping-tools.json" "$WORK_DIR/mapping-command.bin"
    release_resources
    trap 'exit 130' INT
    trap 'exit 143' TERM
    if (( rc == 0 )); then MESSAGE="Картирование завершено: $MAP_DIRECTORY";
    else MESSAGE=${MESSAGE:-"Картирование не завершено. См. $LOG_FILE"}; fi
    if [[ -n $MAP_DIRECTORY && -f $MAP_DIRECTORY/mapping-report.txt ]]; then
        [[ ! -s $MAP_DIRECTORY/logs/memory-warning.log ]] || warning=$(< "$MAP_DIRECTORY/logs/memory-warning.log")
        mapping_print_report "$MAP_DIRECTORY/mapping-report.txt" "$warning"
    fi
    printf '%s\nЖурнал: %s\n' "$MESSAGE" "$LOG_FILE"
    mapping_activity 'Обработка завершена'
    return "$rc"
}

mapping_cli() {
    local name= config=
    while (( $# )); do
        (( $# >= 2 )) || { printf 'Нужно значение для %s\n' "$1" >&2; return 2; }
        case "$1" in --project) name=$2 ;; --config) config=$2 ;; *) printf 'Неизвестный аргумент: %s\n' "$1" >&2; return 2 ;; esac
        shift 2
    done
    valid_project_name "$name" && [[ -f $config ]] || { printf 'Нужны --project ИМЯ --config JSON\n' >&2; return 2; }
    CURRENT_PROJECT="$PROJECTS_ROOT/$name"
    mapping_from_config "$(realpath -- "$config")"
}

mapping_ask() {
    draw_window
    line 10 'КАРТИРОВАНИЕ — настройки'
    line 12 "$1"
    line 14 "${3:-}"
    line "$((HEIGHT - 2))" "[0] Отмена${2:+ | Enter: $2}"
    read_input '> ' || return 1
    [[ $INPUT != 0 ]] || return 1
    [[ -n $INPUT ]] || INPUT=${2:-}
    [[ -n $INPUT ]]
}

mapping_choose_read() {
    local role=$1 page=0 size=$((HEIGHT-15)) n start end index
    while :; do
        draw_window; line 10 "КАРТИРОВАНИЕ — выберите $role"
        line 11 "${MAP_MODE_NOTICE:-Назначьте файл прочтений.}"
        start=$((page*size)); end=$((start+size)); (( end <= ${#FASTQ_FILES[@]} )) || end=${#FASTQ_FILES[@]}
        for ((n=start;n<end;n++)); do line "$((12+n-start))" "[$((n+1))] ${FASTQ_FILES[n]}"; done
        line "$((HEIGHT - 2))" '[0] Отмена | [>] Далее | [<] Назад'
        read_input 'Номер: ' || return 1
        case "$INPUT" in 0) return 1 ;; '>') (( end >= ${#FASTQ_FILES[@]} )) || page=$((page+1)); continue ;; '<') (( page == 0 )) || page=$((page-1)); continue ;; esac
        if [[ $INPUT =~ ^[1-9][0-9]{0,7}$ ]]; then
            index=$((10#$INPUT-1))
            if (( index < ${#FASTQ_FILES[@]} )); then INPUT=${FASTQ_FILES[index]}; return 0; fi
        fi
    done
}

mapping_choose_jobs() {
    local mode=$1 catalog=$2 selected=$3 page=0 manual=0 size=$((HEIGHT-16)) n start end message= unmatched label
    local -a labels=() extra=() rows=() WINDOW_ROWS
    (( size > 0 )) || size=1
    analyzer_python -m ngsme_history.mapping_selection catalog --output "$catalog" "${FASTQ_FILES[@]}" || return 1
    unmatched=$(analyzer_python -c 'import json,sys; print(len(json.load(open(sys.argv[1]))["unmatched_indices"]))' "$catalog") || return 1
    while :; do
        mapfile -d '' -t labels < <(analyzer_python - "$catalog" "$mode" "$manual" "$CURRENT_PROJECT/FastQ" <<'PY'
import json,sys
from pathlib import Path
from ngsme_history.mapping_selection import read_names
c=json.load(open(sys.argv[1],encoding='utf-8'))
base=Path(sys.argv[4])
if sys.argv[2]=='se' or sys.argv[3]=='1':
    labels=[str(Path(p).relative_to(base)) if base in Path(p).parents else p for p in c['files']]
else:
    labels=[read_names({'R1':c['files'][p['r1_index']-1], 'R2':c['files'][p['r2_index']-1]},base) for p in c['pairs']]
sys.stdout.buffer.write(b''.join(x.encode('utf-8')+b'\0' for x in labels))
PY
)
        draw_window; line 10 "КАРТИРОВАНИЕ — выбор $mode: файлы / пары"
        if [[ $mode == pe && $manual == 0 ]]; then
            line 11 "Предложенные пары R1 + R2. Без однозначной пары: $unmatched (доступны вручную)."
        else line 11 'Один файл нельзя использовать дважды; для PE укажите R1:R2.'; fi
        rows=()
        for n in "${!labels[@]}"; do window_wrap "[$((n+1))] ${labels[n]}"; rows+=("${WINDOW_ROWS[@]}"); done
        start=$((page*size)); end=$((start+size)); (( end <= ${#rows[@]} )) || end=${#rows[@]}
        for ((n=start;n<end;n++)); do line "$((12+n-start))" "${rows[n]}"; done
        line "$((HEIGHT-4))" "$message"
        if [[ $mode == pe && $manual == 1 ]]; then
            line "$((HEIGHT-3))" 'Введите пары, например 1:2 3:4; [m] — предложенные пары'
        else line "$((HEIGHT-3))" '[a] Все | Номера: 1 3-5 | [m] Ручные пары (PE)'; fi
        line "$((HEIGHT-2))" '[0] Отмена | [>] Далее | [<] Назад'
        read_input 'Выбор: ' || return 1
        case "$INPUT" in
            0) return 1 ;;
            '>') (( end >= ${#rows[@]} )) || page=$((page+1)); continue ;;
            '<') (( page == 0 )) || page=$((page-1)); continue ;;
            m|M) if [[ $mode == pe ]]; then manual=$((1-manual)); page=0; fi; continue ;;
        esac
        extra=(); (( manual == 0 )) || extra=(--manual)
        if message=$(analyzer_python -m ngsme_history.mapping_selection select --catalog "$catalog" --mode "$mode" \
            --answer "$INPUT" "${extra[@]}" --output "$selected" 2>&1); then break; fi
    done
    # Show every selected pair explicitly, including a manually selected pair.
    mapfile -d '' -t labels < <(analyzer_python - "$selected" "$CURRENT_PROJECT/FastQ" <<'PY'
import json,sys
from pathlib import Path
from ngsme_history.mapping_selection import mapping_roles, read_names
for j in json.load(open(sys.argv[1],encoding='utf-8'))['jobs']:
    sys.stdout.buffer.write(read_names(mapping_roles(j),Path(sys.argv[2])).encode('utf-8')+b'\0')
PY
)
    page=0
    while :; do
        draw_window; line 10 'Подтверждение выбранных файлов / пар'
        line 11 'Проверьте R1 и R2. Содержимое пар будет проверено перед картированием.'
        rows=()
        for label in "${labels[@]}"; do window_wrap "$label"; rows+=("${WINDOW_ROWS[@]}"); done
        start=$((page*size));end=$((start+size)); (( end <= ${#rows[@]} )) || end=${#rows[@]}
        for ((n=start;n<end;n++)); do line "$((12+n-start))" "${rows[n]}"; done
        line "$((HEIGHT-2))" '[1] Подтвердить весь список | [0] Отмена | [>] Далее | [<] Назад'
        read_input 'Действие: ' || return 1
        case "$INPUT" in 1) return 0 ;; 0) return 1 ;; '>') (( end >= ${#rows[@]} )) || page=$((page+1)) ;; '<') (( page == 0 )) || page=$((page-1)) ;; esac
    done
}

mapping_choose_mode() {
    local tool=$1 warning=
    MAP_MODE_NOTICE=
    if [[ $tool == mapme ]]; then
        INPUT=pe
        MAP_MODE_NOTICE="MapMe $MAPME_VERSION: автоматически выбран PE. Модель MAPQ требует исходный FASTA GRCh38.p14 (GCF_000001405.40)."
        progress "$MAP_MODE_NOTICE"
        return 0
    fi
    if [[ $tool == seqmap || $tool == graphmap ]]; then
        INPUT=se
        MAP_MODE_NOTICE="$tool: автоматически выбран SE; каждый файл — отдельное задание."
        progress "$MAP_MODE_NOTICE"
        return 0
    fi
    while :; do
        mapping_ask 'Режим: se (файлы) или pe (пары R1/R2)' '' "${warning:-Каждая пара подтверждается перед запуском.}" || return 1
        INPUT=${INPUT,,}
        case "$INPUT" in se|pe) return 0 ;; *) warning='Введите se или pe; 0 — отмена.' ;; esac
    done
}

mapping_choose_reference() {
    local directory file page=0 size=$((HEIGHT-15)) n start end index
    local -a references=()
    # Uppercase FASTA is canonical; legacy directories stay usable in Linux.
    for directory in "$CURRENT_PROJECT/FASTA" "$CURRENT_PROJECT/Fasta" "$CURRENT_PROJECT/fasta"; do
        [[ -d $directory && ! -L $directory ]] || continue
        while IFS= read -r -d '' file; do
            [[ $file != *[$'\001'-$'\037'$'\177']* ]] && references+=("$file")
        done < <(find "$directory" -type f \( -iname '*.fa' -o -iname '*.fasta' -o -iname '*.fna' -o -iname '*.fsa' -o -iname '*.fa.gz' -o -iname '*.fasta.gz' -o -iname '*.fna.gz' -o -iname '*.fsa.gz' \) -print0 | sort -z)
    done
    if (( ${#references[@]} == 0 )); then
        mapping_ask 'FASTA не найдены. Введите путь к референсу (.fa/.fna/.fasta/.gz)' '' "Папка для референсов: $CURRENT_PROJECT/FASTA"
        return $?
    fi
    while :; do
        draw_window; line 10 'КАРТИРОВАНИЕ — выберите референс FASTA'
        line 11 'Файлы из FASTA; также показаны прежние Fasta/fasta, если они есть.'
        start=$((page*size)); end=$((start+size)); (( end <= ${#references[@]} )) || end=${#references[@]}
        for ((n=start;n<end;n++)); do line "$((12+n-start))" "[$((n+1))] ${references[n]#"$CURRENT_PROJECT/"}"; done
        line "$((HEIGHT-2))" '[0] Отмена | [m] Другой путь | [>] Далее | [<] Назад'
        read_input 'Референс: ' || return 1
        case "$INPUT" in
            0) return 1 ;;
            m|M) mapping_ask 'Путь к референсу FASTA' '' 'Относительный путь — от каталога запуска; ~ поддерживается.'; return $? ;;
            '>') (( end >= ${#references[@]} )) || page=$((page+1)); continue ;;
            '<') (( page == 0 )) || page=$((page-1)); continue ;;
        esac
        if [[ $INPUT =~ ^[1-9][0-9]{0,7}$ ]]; then
            index=$((10#$INPUT-1))
            if (( index < ${#references[@]} )); then INPUT=${references[index]}; return 0; fi
        fi
    done
}

mapping_reference_metadata() {
    local reference=$1 metadata fields errors
    local -a values=()
    MAP_REFERENCE= MAP_ORGANISM= MAP_ASSEMBLY= MAP_METADATA_WARNINGS=
    metadata=$(mktemp "$APP_HOME/logs/mapping-reference-XXXXXX.json") || return 1
    errors=$(mktemp "$APP_HOME/logs/mapping-reference-error-XXXXXX.log") || return 1
    progress 'Чтение заголовков FASTA для определения организма и сборки...'
    if ! analyzer_python -m ngsme_history.reference --reference "$reference" --base "$INVOCATION_DIR" --output "$metadata" 2> "$errors"; then
        MESSAGE=$(< "$errors"); cat -- "$errors" >> "$LOG_FILE"
        rm -f -- "$errors" "$metadata"
        printf '%s\n' "$MESSAGE" >&2
        return 1
    fi
    rm -f -- "$errors"
    fields=$(mktemp "$APP_HOME/logs/mapping-reference-fields-XXXXXX.bin") || return 1
    if ! analyzer_python - "$metadata" > "$fields" <<'PY'
import json,sys
with open(sys.argv[1],encoding='utf-8') as f: data=json.load(f)
values=[data['reference'],data['fields']['organism']['value'] or '',data['fields']['assembly']['value'] or '', '; '.join(data['warnings'])]
sys.stdout.buffer.write(b''.join(v.encode('utf-8')+b'\0' for v in values))
PY
    then rm -f -- "$fields"; return 1; fi
    mapfile -d '' -t values < "$fields"; rm -f -- "$fields"
    (( ${#values[@]} == 4 )) || return 1
    MAP_REFERENCE=${values[0]}; MAP_ORGANISM=${values[1]}; MAP_ASSEMBLY=${values[2]}; MAP_METADATA_WARNINGS=${values[3]}
    printf 'Метаданные FASTA: %s\nОрганизм: %s\nСборка: %s\n%s\n' "$metadata" "$MAP_ORGANISM" "$MAP_ASSEMBLY" "$MAP_METADATA_WARNINGS" >> "$LOG_FILE"
}

mapping_menu() {
    local tool mode ref organism assembly sample library platform threads parallel=1 base= preset= config result choice catalog selected job_count
    local LOG_FILE=
    local -a choices=(graphmap gem3-mapper dragmap hisat-3n nextgenmap minimap2 seqmap bwa hisat2 mapme)
    draw_window; line 10 'КАРТИРОВАНИЕ — выбор программы'
    for choice in "${!choices[@]}"; do
        local label
        if [[ ${choices[choice]} == mapme ]]; then label="MapMe $MAPME_VERSION (только PE)"
        else label=${NAMES[choice+9]}; fi
        [[ ${choices[choice]} != seqmap && ${choices[choice]} != graphmap ]] || label+=' (только SE)'
        line "$((11+choice))" "[$((choice+1))] $label"
    done
    line "$((HEIGHT - 2))" '[0] Назад'
    read_input 'Программа: ' || return 0
    [[ $INPUT =~ ^([1-9]|10)$ ]] || return 0
    tool=${choices[INPUT-1]}
    collect_targets || { pause_screen; return 0; }
    (( ${#FASTQ_FILES[@]} > 0 )) || { MESSAGE='Сначала выберите целевые FASTQ файлы.'; return 0; }
    init_app_home || { MESSAGE='Не удалось подготовить каталог NGSMe.'; return 0; }
    LOG_FILE=$(mktemp "$APP_HOME/logs/mapping-setup-XXXXXX.log") || return 0
    LAST_LOG=$LOG_FILE
    find_analyzer_python || { MESSAGE="Сначала выполните «Установка софта» для NGSMe $VERSION."; return 0; }
    mapping_choose_mode "$tool" || return 0; mode=$INPUT
    catalog=$(mktemp "$APP_HOME/logs/mapping-files-XXXXXX.json") || return 0
    selected=$(mktemp "$APP_HOME/logs/mapping-jobs-XXXXXX.json") || return 0
    mapping_choose_jobs "$mode" "$catalog" "$selected" || return 0
    job_count=$(analyzer_python -c 'import json,sys; print(len(json.load(open(sys.argv[1]))["jobs"]))' "$selected") || return 0
    mapping_choose_reference || return 0; ref=$INPUT
    if ! mapping_reference_metadata "$ref"; then pause_screen; return 0; fi
    ref=$MAP_REFERENCE; organism=$MAP_ORGANISM; assembly=$MAP_ASSEMBLY
    if [[ -z $organism ]]; then
        mapping_ask 'Организм не определён однозначно. Введите название или unknown' '' 'Заголовки FASTA не содержат однозначного значения; подробности в журнале.' || return 0; organism=$INPUT
    fi
    if [[ -z $assembly ]]; then
        mapping_ask 'Сборка не определена однозначно. Введите название или unknown' '' 'Не угадывайте сборку по имени хромосомы; подробности в журнале.' || return 0; assembly=$INPUT
    fi
    progress "FASTA: организм — $organism; сборка — $assembly"
    mapping_ask 'Общий идентификатор биологического образца' "${CURRENT_PROJECT##*/}" 'Все выбранные файлы / пары относятся к этому образцу.' || return 0; sample=$INPUT
    if [[ $tool == mapme ]]; then
        library=dna; platform=illumina
    else
        mapping_ask 'Тип библиотеки: dna или rna' dna || return 0; library=${INPUT,,}
        mapping_ask 'Платформа: illumina / ont / pacbio-hifi / pacbio-clr' illumina || return 0; platform=${INPUT,,}
    fi
    if [[ $tool == seqmap ]]; then
        threads=1
    elif [[ $tool == mapme ]]; then
        threads=$(nproc) || threads=1
        (( threads <= 64 )) || threads=64
    else
        mapping_ask 'Число потоков на одно задание (1–64)' 2 || return 0; threads=$INPUT
    fi
    if (( job_count > 1 )) && [[ $tool != mapme ]]; then
        mapping_ask "Максимум одновременных заданий (1–64), всего $job_count" 2 'Каждое задание использует свой процесс и память. Остальные ждут очереди.' || return 0; parallel=$INPUT
    fi
    if [[ $tool == hisat-3n ]]; then
        mapping_ask 'Подтверждённая конверсия: C,T / T,C / A,G / G,A' '' 'HISAT-3N не заменяет HISAT2 для обычных данных без конверсии.' || return 0; base=$INPUT
    fi
    if [[ $tool == minimap2 ]]; then
        mapping_ask 'Preset minimap2: auto / sr / map-ont / map-hifi / map-pb / lr:hq / splice / splice:hq / splice:sr' auto || return 0; preset=$INPUT
    fi
    config=$(mktemp "$APP_HOME/logs/mapping-config-XXXXXX.json") || return 0
    analyzer_python - "$config" "$INVOCATION_DIR" "$tool" "$mode" "$selected" "$ref" "$organism" "$assembly" "$sample" "$library" "$platform" "$threads" "$base" "$preset" "$parallel" <<'PY'
import json,sys
from pathlib import Path
out,base,tool,mode,selected,ref,org,assembly,sample,library,platform,threads,change,preset,parallel=sys.argv[1:]
c=dict(tool=tool,mode=mode,jobs=json.load(open(selected,encoding='utf-8'))['jobs'],reference=str((Path(base)/Path(ref).expanduser()).resolve()),organism=org,
       assembly=assembly,sample_id=sample,library=library,platform=platform,threads=int(threads),parallel_jobs=int(parallel),options={})
if tool=='mapme' and len(c['jobs'])>1: c['mapme_group_size']='auto'
if change: c['options']['base_change']=change
if preset and preset!='auto': c['options']['preset']=preset
Path(out).write_text(json.dumps(c,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
PY
    result=$?
    if (( result == 0 )) && mapping_validate_config "$config"; then
        draw_window; line 10 "Картирование: $tool / $mode / $library"
        line 11 "Образец: $sample — общий для всех заданий"
        line 12 "Организм: $organism"; line 13 "Сборка: $assembly"; line 14 "FASTA: $ref"
        line 15 "Выбрано заданий: $job_count; общий референс для всех."
        line 16 'Индивидуальные результаты и проверенный общий файл будут сохранены.'
        line 17 "Профиль: ${preset:-стандартный}; конверсия: ${base:-нет}"
        [[ $tool != mapme ]] || line 17 'MapMe: short-pe, CPU, калиброванный MAPQ для каждого конца пары (GRCh38.p14).'
        if [[ $tool == mapme ]] && (( job_count > 1 )); then
            line 18 "MapMe автоматически сгруппирует пары. До $threads потоков вместе с SAMtools."
        else
            line 18 "До $parallel заданий одновременно. Потоков на задание: $threads."
        fi
        line 19 "${MAP_MODE_NOTICE:-SE/PE выбран пользователем.}"
        line "$((HEIGHT-2))" '[1] Запустить | [0] Отмена'
        if read_input 'Действие: ' && [[ $INPUT == 1 ]]; then
            mapping_run_interactive "$config"; result=$?
            (( result == 130 )) || pause_screen
        fi
    else
        MESSAGE=${MESSAGE:-'Некорректные настройки картирования.'}
        window_notice 'КАРТИРОВАНИЕ — настройки не приняты' "$MESSAGE" "Подробности: $LOG_FILE"
        pause_screen
    fi
    # Keep the submitted config as evidence, including invalid configurations.
}
