#!/usr/bin/env bash
# Offline command doubles with small, valid FASTQ inputs and fake QC reports.
set -euo pipefail
command=$1
shift
printf '%s\t' "$command" "$PWD" "$@" >> "$MOCK_ROOT/ngs-calls.tsv"
printf '\n' >> "$MOCK_ROOT/ngs-calls.tsv"

write_fastq() { printf '@read1\nACGT\n+\nIIII\n' > "$1"; }

write_trimmed() {
    local output=$1 empty=${2:-0}
    [[ ${MOCK_TRIM_MISSING:-0} != 1 ]] || return 0
    if [[ ${MOCK_TRIM_BAD:-0} == 1 ]]; then
        printf 'broken gzip\n' > "$output"
    elif [[ $empty == 1 || ${MOCK_TRIM_EMPTY:-0} == 1 ]]; then
        printf '' | gzip -c > "$output"
    else
        printf '@read1\nACGT\n+\nIIII\n' | gzip -c > "$output"
    fi
}

case "$command" in
    prefetch)
        accession=$1
        shift
        [[ $1 == --output-directory && $3 == --max-size && $4 == u ]] || exit 80
        output=$2
        [[ $output == "$PWD/SRA" || $output == "$PWD/SRA/$accession" ]] || exit 81
        # Match prefetch 3.4.1: -O is the parent, not the accession directory itself.
        output="$output/$accession"
        mkdir -p "$output"
        if [[ ${MOCK_SRA_FAIL:-0} == 1 ]]; then
            printf 'partial download\n' > "$output/partial"
            exit 42
        fi
        if [[ ${MOCK_PREFETCH_MISSING:-0} == 1 ]]; then
            exit 0
        fi
        if [[ ${MOCK_PREFETCH_EMPTY:-0} == 1 ]]; then
            : > "$output/$accession.sra"
            exit 0
        fi
        if [[ -s $output/$accession.sra || -s $output/$accession.sralite ]]; then
            printf 'Using existing SRA file\n'
        else
            printf 'mock SRA\n' > "$output/$accession.sra"
        fi
        ;;
    fasterq-dump)
        source=$1
        accession=${source##*/}
        shift
        [[ $1 == --outdir && $3 == --temp && $5 == --threads && $6 == 2 ]] || exit 82
        output=$2
        scratch=$4
        [[ ( -s $source/$accession.sra || -s $source/$accession.sralite ) && -d $output && -d $scratch ]] || exit 83
        [[ ${MOCK_CONVERT_EMPTY:-0} == 0 ]] || exit 0
        extension=${MOCK_FASTQ_EXTENSION:-fastq}
        if [[ ${MOCK_CONVERT_BAD_FORMAT:-0} == 1 ]]; then
            printf '>fasta_header\nACGT\n' > "$output/${accession}_1.$extension"
            printf 'reads written   : 1\n'
            exit 0
        fi
        if [[ ${MOCK_SRA_LAYOUT:-PE} == SE ]]; then
            write_fastq "$output/$accession.$extension"
            written=1
        else
            write_fastq "$output/${accession}_1.$extension"
            write_fastq "$output/${accession}_2.$extension"
            # Include unpaired reads, as the default split-3 mode may do.
            write_fastq "$output/$accession.fastq"
            written=3
        fi
        [[ ${MOCK_CONVERT_FAIL:-0} == 0 ]] || exit 43
        printf 'reads written   : %s\n' "${MOCK_WRITTEN_COUNT:-$written}"
        ;;
    fastqc)
        [[ $1 == --outdir && $3 == --threads && $4 == 1 && $5 == --format && $6 == fastq ]] || exit 84
        output=$2
        source=$7
        [[ $# == 7 && -d $output && -s $source ]] || exit 85
        name=${source##*/}
        [[ $name != "${MOCK_FASTQC_FAIL:-}" ]] || exit 44
        [[ $name != "${MOCK_FASTQC_EMPTY:-}" ]] || exit 0
        for suffix in gz bz2 txt fastq fq csfastq sam bam ubam; do
            name=${name%.$suffix}
        done
        printf '<html>mock report</html>\n' > "$output/${name}_fastqc.html"
        "$NGSME_TEST_PYTHON" "$(dirname -- "$MOCK_NGS_TOOL")/fastqc_fixtures.py" \
            "$output/${name}_fastqc.zip" "${source##*/}"
        ;;
    fastp)
        input1= input2= output1= output2= unpaired1= unpaired2= html= json= detect=0 cut=0
        while (( $# )); do
            case "$1" in
                -i) input1=$2; shift 2 ;;
                -I) input2=$2; shift 2 ;;
                -o) output1=$2; shift 2 ;;
                -O) output2=$2; shift 2 ;;
                --unpaired1) unpaired1=$2; shift 2 ;;
                --unpaired2) unpaired2=$2; shift 2 ;;
                --html) html=$2; shift 2 ;;
                --json) json=$2; shift 2 ;;
                --thread) [[ $2 == 2 ]] || exit 87; shift 2 ;;
                --cut_right_window_size) [[ $2 =~ ^[0-9]+$ ]] || exit 87; shift 2 ;;
                --cut_right_mean_quality) [[ $2 =~ ^[0-9]+$ ]] || exit 87; quality=$2; shift 2 ;;
                --length_required) [[ $2 =~ ^[0-9]+$ ]] || exit 87; shift 2 ;;
                --cut_right) cut=1; shift ;;
                --detect_adapter_for_pe) detect=1; shift ;;
                --disable_adapter_trimming) detect=1; shift ;;
                --adapter_fasta) [[ -s $2 ]] || exit 87; detect=1; shift 2 ;;
                *) exit 88 ;;
            esac
        done
        [[ -s $input1 && -n $output1 && $cut == 1 ]] || exit 89
        (( quality >= 1 && quality <= 30 )) || exit 255
        write_trimmed "$output1"
        [[ ${MOCK_TRIM_FAIL:-0} == 0 ]] || exit 47
        [[ ${MOCK_TRIM_FAIL_QUALITY:-} != "$quality" ]] || exit 47
        if [[ -n $input2 ]]; then
            [[ -s $input2 && $detect == 1 && -n $output2 && -n $unpaired1 && -n $unpaired2 ]] || exit 89
            write_trimmed "$output2"
            write_trimmed "$unpaired1" 1
            write_trimmed "$unpaired2" 1
        fi
        if [[ ${MOCK_TRIM_NO_REPORT:-0} == 0 ]]; then
            printf '<html>mock fastp report</html>\n' > "$html"
            printf '{"summary":{"before_filtering":{"total_reads":1},"after_filtering":{"total_reads":1}}}\n' > "$json"
        fi
        ;;
    trimmomatic)
        mode=$1
        [[ $2 == -threads && $3 == 2 && $4 == -phred33 && $5 == -summary ]] || exit 90
        summary=$6
        shift 6
        if [[ $mode == PE ]]; then
            [[ $1 == -validatePairs && -s $2 && -s $3 ]] || exit 91
            for output in "$4" "$6"; do write_trimmed "$output"; done
            for output in "$5" "$7"; do write_trimmed "$output" 1; done
            shift 7
        else
            [[ $mode == SE && -s $1 ]] || exit 92
            write_trimmed "$2"
            shift 2
        fi
        if [[ $1 == ILLUMINACLIP:* ]]; then shift; fi
        [[ $# == 2 && $1 =~ ^SLIDINGWINDOW:[0-9]+:[0-9]+$ && $2 =~ ^MINLEN:[0-9]+$ ]] || exit 92
        [[ ${MOCK_TRIM_FAIL:-0} == 0 ]] || exit 47
        [[ ${MOCK_TRIM_NO_REPORT:-0} == 1 ]] || printf 'mock trimming summary\n' > "$summary"
        ;;
    cutadapt|sickle|bbduk.sh|trim_galore)
        outputs=() inputs=() report= directory= basename= paired=0
        [[ $command != sickle ]] || { [[ $1 != pe ]] || paired=1; shift; }
        while (( $# )); do
            case "$1" in
                -o|-p|-s) outputs+=("$2"); shift 2 ;;
                -f|-r) inputs+=("$2"); shift 2 ;;
                --json) report=$2; shift 2 ;;
                --output_dir) directory=$2; shift 2 ;;
                --basename) basename=$2; shift 2 ;;
                --paired) paired=1; shift ;;
                --phred33|-g|-x) shift ;;
                -j|--quality-base|-q|-m|-t|-l|--quality|--length|--cores|--adapter|--adapter2|-a|-A) shift 2 ;;
                --pair-filter=any|-Xmx*|threads=*|qin=*|interleaved=*|qtrim=*|trimq=*|minlen=*|overwrite=*|requirebothbad=*|ref=*|ktrim=*|k=*|mink=*|hdist=*) shift ;;
                in=*|in2=*) inputs+=("${1#*=}"); shift ;;
                out=*|out2=*) outputs+=("${1#*=}"); shift ;;
                *) [[ -s $1 ]] || exit 93; inputs+=("$1"); shift ;;
            esac
        done
        for input in "${inputs[@]}"; do [[ -s $input ]] || exit 93; done
        [[ ${MOCK_TRIM_FAIL:-0} == 0 ]] || exit 47
        if [[ $command == trim_galore ]]; then
            if (( paired )); then outputs=("$directory/${basename}_val_1.fq.gz" "$directory/${basename}_val_2.fq.gz")
            else outputs=("$directory/${basename}_trimmed.fq.gz"); fi
            report="$directory/${basename}_trimming_report.txt"
        fi
        for output in "${outputs[@]}"; do write_trimmed "$output"; done
        [[ -z $report || ${MOCK_TRIM_NO_REPORT:-0} == 1 ]] || printf '{}\n' > "$report"
        printf 'Mock trimming completed\n'
        ;;
    *) exit 86 ;;
esac
