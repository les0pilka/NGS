# Project quality tools. FastQC retains its read-selection workflow.
quality_menu() {
    local item key index needed exe version rc
    local -a args names=('fastqc' 'qualimap' 'picard' 'gatk4' 'multiqc')
    while :; do
        draw_window
        line 10 'ОЦЕНКА КАЧЕСТВА'
        line 11 '[1] FastQC — качество прочтений'
        line 12 '[2] Qualimap — качество картирования BAM'
        line 13 '[3] Picard MarkDuplicates — пометить дубликаты'
        line 14 '[4] GATK BaseRecalibrator + ApplyBQSR — перекалибровать BAM'
        line 15 '[5] MultiQC — сводка отчётов'
        line "$((HEIGHT-2))" '[0] Меню проекта'
        read_input 'Программа: ' || return
        case "$INPUT" in 0) return ;; 1) process_fastqc; continue ;; [2-5]) item=$INPUT ;; *) continue ;; esac
        key=${names[item-1]}
        start_project_operation quality || { finish_project_operation; return 1; }
        args=(); rc=0
        for needed in "$key" samtools; do
            [[ $key != multiqc || $needed != samtools ]] || continue
            for index in "${!PACKAGES[@]}"; do [[ ${PACKAGES[index]} == "$needed" ]] && break; done
            resolve_project_tool "$index" || { rc=1; break; }
            exe=$needed; [[ $needed != gatk4 ]] || exe=gatk
            version=$(check_tool "$needed" "${PREFIXES[index]}" 2>> "$LOG_FILE") || { rc=1; break; }
            args+=(--tool "$needed" "${PREFIXES[index]}" "$exe" "$version")
        done
        if (( rc==0 )); then
            args=("$key" --context "$HISTORY_CONTEXT" --conda "$CONDA_BIN" --invocation "$INVOCATION_DIR" "${args[@]}")
            if (( FULLSCREEN )); then
                draw_window
                analyzer_python -m ngsme_history.quality_cli "${args[@]}" --window 2>> "$LOG_FILE" || rc=$?
            else
                analyzer_python -m ngsme_history.quality_cli "${args[@]}" 2>&1 | tee -a "$LOG_FILE"; rc=${PIPESTATUS[0]}
            fi
        else
            cycle_call abort --context "$HISTORY_CONTEXT" --reason "Не удалось подготовить программу $needed для оценки качества." >>"$LOG_FILE" 2>&1
        fi
        if (( rc==0 )); then MESSAGE='Оценка завершена. Результаты в Quality/.'
        elif (( rc==130 )); then MESSAGE='Оценка отменена.'
        else MESSAGE="${MESSAGE:-Ошибка оценки качества. См. журнал.}"; fi
        finish_project_operation
    done
}
