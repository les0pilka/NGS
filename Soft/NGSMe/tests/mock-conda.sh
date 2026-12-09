#!/usr/bin/env bash
# Test double only: no package downloads and no calls to a real conda.
set -o pipefail
printf '%s\t' "$@" >> "$MOCK_ROOT/calls.tsv"
printf '\n' >> "$MOCK_ROOT/calls.tsv"

make_command() {
    mkdir -p "$1/bin"
    printf '#!/usr/bin/env bash\n[[ ! -f ${0%%/*}/../broken ]] || exit 9\nprintf "mock version 1.0 GraphMap NextGenMap SeqMap Version: 1.0 VarScan VarDict Clair3 Platypus speedseq var\\n"\n' \
        > "$1/bin/$2"
    chmod +x "$1/bin/$2"
}

case "${1:-}" in
    info)
        printf '%s\n' "$MOCK_ROOT/base"
        ;;
    env)
        [[ ${MOCK_ENV_FAIL:-0} == 0 ]] || exit 7
        if [[ ${MOCK_JSON_BAD:-0} == 1 ]]; then
            printf 'this is not JSON\n'
        else
            "$NGSME_TEST_PYTHON" -c \
                'import json,sys; print(json.dumps({"envs":sys.stdin.read().splitlines()}))' \
                < "$MOCK_ROOT/registry"
        fi
        ;;
    run)
        shift
        [[ $1 == --no-capture-output && $2 == --prefix ]] || exit 94
        prefix=$3
        shift 3
        [[ $1 == "$prefix/bin/"* ]] || exit 95
        [[ ! -f $prefix/broken ]] || exit 9
        case "${1##*/} ${2:-}" in
            'qualimap --help') printf 'QualiMap v.2.3\nbamqc\n'; exit 0 ;;
            'picard MarkDuplicates') [[ ${3:-} == --version ]] && { printf 'Version:3.5.0\n'; exit 1; } ;;
        esac
        if [[ ${1##*/} =~ ^(graphmap2?|gem-mapper|gem-indexer|dragen-os|ngm|seqmap|bwa|hisat2.*|hisat-3n.*|minimap2|samtools|varscan|vardict-java|run_clair3.sh|platypus|speedseq)$ || ${1##*/} == python || ${2:-} == --version || ${2:-} == -version ]]; then
            "$@"
        else
            command=${1##*/}
            shift
            bash "$MOCK_NGS_TOOL" "$command" "$@"
        fi
        ;;
    create|install)
        mode=$1
        shift
        prefix= package= channels= strict=0 override=0 yes=0
        while (( $# )); do
            case "$1" in
                --prefix) prefix=$2; shift 2 ;;
                --channel) channels+="$2 "; shift 2 ;;
                --strict-channel-priority) strict=1; shift ;;
                --override-channels) override=1; shift ;;
                --yes) yes=1; shift ;;
                --force-reinstall) shift ;;
                python=*) package=fastqc-analyzer; shift ;;
                graphmap=*) package=graphmap; shift ;;
                octopus=*) package=octopus; shift ;;
                strelka=*) package=strelka; shift ;;
                libsqlite|libgomp|libstdcxx) package=mapme; shift ;;
                pip|htslib|reportlab*|python-docx*) shift ;;
                *) package=$1; shift ;;
            esac
        done
        # Any attempt to touch a user's existing environment fails the test.
        [[ $prefix == "$NGSME_HOME/envs/"* ]] || exit 96
        [[ $channels == 'conda-forge bioconda ' && $strict$override$yes == 111 ]] || exit 97
        if [[ $package == "${MOCK_FAIL_PACKAGE:-}" ]]; then
            printf 'Simulated network/solver error\n' >&2
            exit 42
        fi
        mkdir -p "$prefix/conda-meta"
        : > "$prefix/conda-meta/history"
        rm -f -- "$prefix/broken"
        case "$package" in
            mapme) mkdir -p "$prefix/lib" ;;
            sra-tools)
                make_command "$prefix" prefetch
                make_command "$prefix" fasterq-dump
                ;;
            fastqc|trimmomatic|fastp|cutadapt) make_command "$prefix" "$package" ;;
            qualimap|picard|multiqc) make_command "$prefix" "$package" ;;
            gatk4) make_command "$prefix" gatk ;;
            trim-galore) make_command "$prefix" trim_galore ;;
            bbmap) make_command "$prefix" bbduk.sh ;;
            sickle-trim) make_command "$prefix" sickle ;;
            graphmap) make_command "$prefix" graphmap2 ;;
            gem3-mapper) make_command "$prefix" gem-mapper; make_command "$prefix" gem-indexer ;;
            dragmap) make_command "$prefix" dragen-os ;;
            nextgenmap) make_command "$prefix" ngm ;;
            seqmap|bwa|minimap2) make_command "$prefix" "$package" ;;
            samtools) for cmd in samtools bgzip tabix; do make_command "$prefix" "$cmd"; done ;;
            hisat2|hisat-3n) make_command "$prefix" "$package"; make_command "$prefix" "$package-build" ;;
            freebayes|bcftools|varscan|octopus) make_command "$prefix" "$package" ;;
            apptainer) make_command "$prefix" run_deepvariant ;;
            curl) for cmd in speedseq freebayes sambamba parallel vawk bgzip tabix; do make_command "$prefix" "$cmd"; done ;;
            nvc) make_command "$prefix" naive_variant_caller.py ;;
            vardict-java) for cmd in vardict-java teststrandbias.R var2vcf_valid.pl; do make_command "$prefix" "$cmd"; done ;;
            clair3) make_command "$prefix" run_clair3.sh ;;
            strelka) for cmd in configureStrelkaGermlineWorkflow.py configureStrelkaSomaticWorkflow.py; do make_command "$prefix" "$cmd"; done ;;
            platypus-variant) make_command "$prefix" platypus ;;
            fastqc-analyzer)
                mkdir -p "$prefix/bin"
                printf '#!/usr/bin/env bash\nexec "$NGSME_TEST_PYTHON" -I "$MOCK_ANALYZER_HELPER" "$(dirname -- "$(dirname -- "$0")")" "$NGSME_ANALYZER_WHEEL" "$@"\n' > "$prefix/bin/python"
                chmod +x "$prefix/bin/python"
                ;;
            *) exit 98 ;;
        esac
        if [[ $package == "${MOCK_BAD_PACKAGE:-}" ]]; then
            : > "$prefix/broken"
        fi
        printf '%s\n' "$prefix" >> "$MOCK_ROOT/registry"
        ;;
    *) exit 99 ;;
esac
