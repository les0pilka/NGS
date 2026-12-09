# Manual variant calling. Programs are resolved in their own Conda prefixes.
check_variant_tool() {
    local tool=$1 p=$2 cmd
    case "$tool" in
        freebayes|bcftools) check_command "$p" "$tool" --version ;;
        octopus) (ulimit -c 0; check_command "$p" "$tool" --version) ;;
        nvc) check_command "$p" naive_variant_caller.py --version ;;
        speedseq)
            for cmd in freebayes sambamba parallel vawk bgzip tabix; do [[ -x $p/bin/$cmd ]] || return 1; done
            mapping_probe "$p" speedseq 'speedseq var' var -h ;;
        deepvariant)
            if [[ -x $p/bin/run_deepvariant ]]; then check_command "$p" run_deepvariant --version
            else
                [[ -s $p/share/ngsme/deepvariant-1.9.0.sif && -x $p/bin/apptainer ]] || return 1
                timeout -k 5 90 "$CONDA_BIN" run --no-capture-output --prefix "$p" "$p/bin/apptainer" exec --cleanenv \
                    "$p/share/ngsme/deepvariant-1.9.0.sif" /opt/deepvariant/bin/run_deepvariant --version
            fi ;;
        varscan) mapping_probe "$p" varscan 'VarScan' ;;
        vardict-java)
            [[ -x $p/bin/teststrandbias.R && -x $p/bin/var2vcf_valid.pl ]] &&
                mapping_probe "$p" vardict-java 'VarDict|vardict|usage:' -h ;;
        clair3) mapping_probe "$p" run_clair3.sh 'Clair3|clair3' --help ;;
        strelka)
            [[ -x $p/bin/configureStrelkaSomaticWorkflow.py ]] &&
                check_command "$p" configureStrelkaGermlineWorkflow.py --version || return 1
            if [[ -f $p/conda-meta/strelka-2.9.10-hdfd78af_2.json ]]; then
                # This build may pass --version but crash in the somatic executable.
                local probe rc
                probe=$(mktemp -d /tmp/ngsme-strelka-check.XXXXXXXX) || return 1
                (cd -- "$probe" && ulimit -c 0 && timeout -k 5 90 "$CONDA_BIN" run --no-capture-output \
                    --prefix "$p" "$p/bin/runStrelkaSomaticWorkflowDemo.bash") > "$probe/demo.log" 2>&1
                rc=$?
                tail -n 5 -- "$probe/demo.log"
                rm -rf -- "$probe"
                return "$rc"
            fi ;;
        platypus-variant) mapping_probe "$p" platypus 'Platypus|platypus|callVariants' callVariants --help ;;
    esac
}

install_speedseq_var() {
    local p=$1 tmp
    if [[ -x $p/bin/speedseq ]] && check_variant_tool speedseq "$p"; then return 0; fi
    tmp=$(mktemp "$p/bin/.speedseq.XXXXXX") || return 1
    if "$p/bin/curl" --fail --location --retry 2 --output "$tmp" \
        https://raw.githubusercontent.com/hall-lab/speedseq/v0.1.2/bin/speedseq &&
        printf '%s  %s\n' 1832bbd1188607a91e27f2b913262ae194701116e70e7adfa1f04fd87c7c28cd "$tmp" | sha256sum -c &&
        chmod 755 "$tmp" && mv -- "$tmp" "$p/bin/speedseq"; then return 0; fi
    rm -f -- "$tmp"; return 1
}

install_deepvariant_image() {
    local p=$1 image="$1/share/ngsme/deepvariant-1.9.0.sif" tmp
    if [[ -x $p/bin/run_deepvariant || -s $image ]] && check_variant_tool deepvariant "$p"; then return 0; fi
    mkdir -p -- "${image%/*}" || return 1
    tmp=$(mktemp -d "${image%/*}/.pull-XXXXXX") || return 1
    printf 'Установка официального CPU-образа google/deepvariant:1.9.0. Загрузка может занять несколько ГБ.\n'
    "$CONDA_BIN" run --no-capture-output --prefix "$p" "$p/bin/apptainer" pull --disable-cache \
        "$tmp/image.sif" docker://google/deepvariant:1.9.0 &&
        mv -- "$tmp/image.sif" "$image"
    local rc=$?
    rm -f -- "$tmp/image.sif"; rmdir -- "$tmp" 2>/dev/null || :
    return "$rc"
}

variant_choose_tool() {
    local page=0 n start end size=$((HEIGHT-14)) count=$CALLER_COUNT
    while :; do
        draw_window; line 10 'Variant Calling — выберите программу'
        start=$((page*size)); end=$((start+size)); (( end <= count )) || end=$count
        for ((n=start;n<end;n++)); do line "$((11+n-start))" "[$((n+1))] ${NAMES[CALLER_OFFSET+n]}"; done
        line "$((HEIGHT-2))" '[0] Назад | [>] Далее | [<] Назад по списку'
        read_input 'Программа: ' || return 1
        case "$INPUT" in
            0) return 1 ;;
            '>') (( end >= count )) || page=$((page+1));;
            '<') (( page == 0 )) || page=$((page-1));;
            *) if [[ $INPUT =~ ^[1-9][0-9]?$ ]] && ((10#$INPUT<=count)); then
                   VARIANT_INDEX=$((CALLER_OFFSET+10#$INPUT-1)); return 0; fi ;;
        esac
    done
}

variant_interrupt() {
    local rc=$1
    if [[ -n $VARIANT_PID ]]; then kill -TERM "$VARIANT_PID" 2>/dev/null || :; wait "$VARIANT_PID" || :; fi
    if [[ -n $HISTORY_CONTEXT ]]; then history_bridge close >> "$LOG_FILE" 2>&1 || :; HISTORY_CONTEXT=; fi
    exit "$rc"
}

variant_menu() {
    local VARIANT_INDEX VARIANT_PID= draft rc start frame=0 tool sam_prefix caller_prefix
    local -a frames=('|' '/' '-' $'\\')
    variant_choose_tool || return 0
    tool=${PACKAGES[VARIANT_INDEX]}
    init_app_home || { MESSAGE='Каталог NGSMe недоступен.'; return 1; }
    WORK_DIR=$(mktemp -d "$APP_HOME/.work.XXXXXX") || return 1
    draft="$WORK_DIR/calling-plan.json"
    LOG_FILE=$(mktemp "$APP_HOME/logs/variant-setup-XXXXXX.log") || { release_resources; return 1; }
    LAST_LOG=$LOG_FILE
    if find_analyzer_python && resolve_project_tool "$VARIANT_INDEX" && resolve_project_tool 18; then
        caller_prefix=${PREFIXES[VARIANT_INDEX]}; sam_prefix=${PREFIXES[18]}
        local -a prepare=(prepare --project "$CURRENT_PROJECT" --invocation "$INVOCATION_DIR"
            --tool "$tool" --prefix "$caller_prefix" --sam-prefix "$sam_prefix" --conda "$CONDA_BIN" --plan "$draft")
        if (( FULLSCREEN )); then
            draw_window
            analyzer_python -m ngsme_history.calling "${prepare[@]}" --window 2>> "$LOG_FILE"; rc=$?
        else analyzer_python -m ngsme_history.calling "${prepare[@]}"; rc=$?; fi
    else rc=3; fi
    if (( rc != 0 )); then
        [[ $rc != 2 ]] || MESSAGE='Запуск отменён.'
        if (( rc != 2 )); then
            window_notice 'VARIANT CALLING' "${MESSAGE:-Параметры не приняты.}" "$(tail -n 1 -- "$LOG_FILE")"
            pause_screen
        fi
        rm -f -- "$draft"; release_resources; LOG_FILE=; return 0
    fi
    # Hold the confirmed draft until the project lock and history session exist.
    local setup_dir=$WORK_DIR
    if ! start_project_operation variant-calling; then
        rm -f -- "$draft" "$setup_dir/envs.json" "$setup_dir/prefixes"
        rmdir -- "$setup_dir" 2>/dev/null || :
        finish_project_operation; return 1
    fi
    if ! mv -- "$draft" "$WORK_DIR/calling-plan.json"; then
        MESSAGE='Не удалось передать подтверждённый план.'; finish_project_operation; return 1
    fi
    rm -f -- "$setup_dir/envs.json" "$setup_dir/prefixes"; rmdir -- "$setup_dir" 2>/dev/null || :
    draft="$WORK_DIR/calling-plan.json"
    draw_window; line 10 "Variant Calling — ${NAMES[VARIANT_INDEX]}"
    line "$((HEIGHT-2))" 'Q — отменить коллинг | Ctrl+C — закрыть NGSMe'
    trap 'variant_interrupt 130' INT; trap 'variant_interrupt 143' TERM
    "$ANALYZER_PYTHON" -I -m ngsme_history.calling execute --context "$HISTORY_CONTEXT" --plan "$draft" >> "$LOG_FILE" 2>&1 &
    VARIANT_PID=$!; start=$SECONDS
    while kill -0 "$VARIANT_PID" 2>/dev/null; do
        if (( FULLSCREEN )); then
            line 14 "[${frames[frame%4]}] Прошло $((SECONDS-start)) с"; frame=$((frame+1))
            if IFS= read -rsn1 -t 0.2 && [[ ${REPLY,,} == q ]]; then kill -TERM "$VARIANT_PID" 2>/dev/null || :; break; fi
        else sleep 0.2; fi
    done
    wait "$VARIANT_PID"; rc=$?; VARIANT_PID=
    trap 'exit 130' INT; trap 'exit 143' TERM
    if (( rc == 0 )); then MESSAGE="Готово: $(tail -n 1 -- "$LOG_FILE")"
    elif (( rc == 130 || rc == 143 )); then MESSAGE='Коллинг отменён.'
    else MESSAGE="Коллинг завершился с ошибкой (код $rc). См. журнал."; fi
    rm -f -- "$draft"; finish_project_operation
}
