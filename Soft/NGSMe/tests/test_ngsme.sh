#!/usr/bin/env bash
# Integration scenarios for the menu and installer, using only a fake conda.
set -euo pipefail

PROJECT=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd -P)
EXPECTED_MAPME=$(awk -F= '/^MAPME_VERSION=/ {print $2}' "$PROJECT/ngsme.sh")
PREVIOUS_MAPME=0.2.19
TEST_PARENT="$PROJECT/tests/.tmp"
mkdir -p "$TEST_PARENT"
TEST_ROOT=$(mktemp -d "$TEST_PARENT/ngsme-test.XXXXXX")
export NGSME_TEST_PYTHON=${NGSME_TEST_PYTHON:-$(command -v python3 || command -v python)}
export TERM=dumb
PASS=0

cleanup_tests() {
    if [[ ${NGSME_TEST_KEEP:-0} == 1 ]]; then
        printf 'Test artifacts retained: %s\n' "$TEST_ROOT"
        return
    fi
    # Explicitly bound recursive deletion to this run's freshly created test directory.
    local resolved
    resolved=$(cd -- "$TEST_ROOT" && pwd -P) || return
    if [[ $resolved == "$TEST_PARENT"/ngsme-test.* && $resolved != "$TEST_PARENT" ]]; then
        rm -rf -- "$resolved"
    fi
    rmdir -- "$TEST_PARENT" 2>/dev/null || :
}
trap cleanup_tests EXIT

fail() { printf 'FAIL: %s\n' "$*" >&2; exit 1; }
pass() { PASS=$((PASS + 1)); printf 'PASS: %s\n' "$1"; }
contains() { grep -Fq -- "$2" "$1" || fail "$1 does not contain: $2"; }

new_case() {
    export MOCK_ROOT="$TEST_ROOT/$1"
    export NGSME_HOME="$MOCK_ROOT/ngsme data"
    export NGSME_CONDA_EXE="$MOCK_ROOT/conda"
    export MOCK_FAIL_PACKAGE= MOCK_BAD_PACKAGE= MOCK_ENV_FAIL=0 MOCK_JSON_BAD=0
    export MOCK_NGS_TOOL="$PROJECT/tests/mock-ngs-tools.sh"
    export MOCK_SRA_FAIL=0 MOCK_CONVERT_FAIL=0 MOCK_CONVERT_EMPTY=0 MOCK_SRA_LAYOUT=PE
    export MOCK_PREFETCH_MISSING=0 MOCK_PREFETCH_EMPTY=0
    export MOCK_FASTQ_EXTENSION=fastq MOCK_CONVERT_BAD_FORMAT=0 MOCK_WRITTEN_COUNT=
    export MOCK_FASTQC_FAIL= MOCK_FASTQC_EMPTY=
    export MOCK_TRIM_FAIL=0 MOCK_TRIM_MISSING=0 MOCK_TRIM_BAD=0 MOCK_TRIM_EMPTY=0 MOCK_TRIM_NO_REPORT=0
    export MOCK_TRIM_FAIL_QUALITY= MOCK_PIP_FAIL=0
    export MOCK_ANALYZER_HELPER="$PROJECT/tests/analyzer_test_python.py"
    export NGSME_ANALYZER_WHEEL="$PROJECT/wheels/fastqc_analyzer-0.1.0-py3-none-any.whl"
    [[ -f $NGSME_ANALYZER_WHEEL ]] || export NGSME_ANALYZER_WHEEL="$PROJECT/dist/fastqc_analyzer-0.1.0-py3-none-any.whl"
    export NGSME_ANALYZER_AUTO=0 NGSME_ANALYZER_PYTHON="$MOCK_ROOT/analyzer-python" NGSME_ANALYZER_CONFIG= NGSME_ANALYZER_METADATA=
    mkdir -p "$MOCK_ROOT/base/conda-meta" "$MOCK_ROOT/base/bin"
    cp "$PROJECT/tests/mock-conda.sh" "$NGSME_CONDA_EXE"
    chmod +x "$NGSME_CONDA_EXE"
    printf '#!/usr/bin/env bash\nexec "$NGSME_TEST_PYTHON" "$@"\n' > "$MOCK_ROOT/base/bin/python"
    chmod +x "$MOCK_ROOT/base/bin/python"
    printf '%s\n' "$MOCK_ROOT/base" > "$MOCK_ROOT/registry"
    : > "$MOCK_ROOT/calls.tsv"
    cp "$PROJECT/ngsme.sh" "$MOCK_ROOT/ngsme.sh"
    cp -r "$PROJECT/lib" "$MOCK_ROOT/lib"
    ln -s -- "$PROJECT/third_party" "$MOCK_ROOT/third_party"
    printf '#!/usr/bin/env bash\nexec "$NGSME_TEST_PYTHON" -I "$MOCK_ANALYZER_HELPER" "$MOCK_ROOT" "$NGSME_ANALYZER_WHEEL" "$@"\n' > "$NGSME_ANALYZER_PYTHON"
    chmod +x "$NGSME_ANALYZER_PYTHON"
    : > "$MOCK_ROOT/analyzer-installed"
}

add_analyzer_env() {
    local prefix="$NGSME_HOME/envs/ngsme-fastqc-analyzer"
    mkdir -p "$prefix/bin" "$prefix/conda-meta"
    : > "$prefix/conda-meta/history"
    : > "$prefix.ngsme-owner"
    : > "$prefix/analyzer-installed"
    printf '#!/usr/bin/env bash\nexec "$NGSME_TEST_PYTHON" -I "$MOCK_ANALYZER_HELPER" "$(dirname -- "$(dirname -- "$0")")" "$NGSME_ANALYZER_WHEEL" "$@"\n' > "$prefix/bin/python"
    chmod +x "$prefix/bin/python"
}

add_env() {
    local prefix="$MOCK_ROOT/$1" cmd
    shift
    mkdir -p "$prefix/conda-meta" "$prefix/bin"
    : > "$prefix/conda-meta/history"
    for cmd in "$@"; do
        printf '#!/usr/bin/env bash\nprintf "mock version 1.0 GraphMap NextGenMap SeqMap Version: 1.0 VarScan VarDict Clair3 Platypus speedseq var\\n"\n' > "$prefix/bin/$cmd"
        if [[ $cmd == mapme ]]; then
            printf '#!/bin/sh\necho "mapme %s"\n' "$EXPECTED_MAPME" > "$prefix/bin/$cmd"
        fi
        chmod +x "$prefix/bin/$cmd"
    done
    printf '%s\n' "$prefix" >> "$MOCK_ROOT/registry"
}

run_menu() {
    (cd -- "$MOCK_ROOT" && printf '%s' "${1:-$'1\n\n0\n'}" | bash "$MOCK_ROOT/ngsme.sh") \
        > "$MOCK_ROOT/output" 2>&1
    [[ ! -d $NGSME_HOME/.install.lock ]] || fail 'lock was not released'
}

creates() { awk -F '\t' '$1 == "create" {n++} END {print n+0}' "$MOCK_ROOT/calls.tsv"; }
installs() { awk -F '\t' '$1 == "install" {n++} END {print n+0}' "$MOCK_ROOT/calls.tsv"; }

project_fixture() {
    mkdir -p "$MOCK_ROOT/projects/Test project/FastQ"
    add_env 'NGS tools' prefetch fasterq-dump fastqc
}
write_reads() { printf '@read1\nACGT\n+\nIIII\n' > "$1"; }
ngs_count() { awk -F '\t' -v cmd="$1" '$1 == cmd {n++} END {print n+0}' "$MOCK_ROOT/ngs-calls.tsv"; }

trim_fixture() {
    project_fixture
    add_env 'trimming tools' fastp trimmomatic trim_galore cutadapt bbduk.sh sickle
    trim_root="$MOCK_ROOT/projects/Test project"
    write_reads "$trim_root/FastQ/sample_R1.fastq"
    write_reads "$trim_root/FastQ/sample_R2.fastq"
}

test_analyzer_failure() {
    new_case analyzer_corrupt_zip
    project_fixture
    mkdir -p "$MOCK_ROOT/projects/Test project/FastQC"
    printf 'corrupt archive' > "$MOCK_ROOT/projects/Test project/FastQC/bad_fastqc.zip"
    local original
    original=$(cksum "$MOCK_ROOT/projects/Test project/FastQC/bad_fastqc.zip")
    run_menu $'3\n1\n5\n1\n1\n\n0\n0\n0\n'
    contains "$MOCK_ROOT/output" 'Заключений сохранено: 0; ошибок анализатора: 1'
    [[ $(cksum "$MOCK_ROOT/projects/Test project/FastQC/bad_fastqc.zip") == "$original" ]] || fail 'analyzer modified input'
    [[ $(find "$MOCK_ROOT/projects/Test project/FastQC/Analysis" -name 'analysis.json' | wc -l) == 0 ]] || fail 'failed analysis published JSON'
    grep -F 'код 3' "$MOCK_ROOT/projects/Test project/logs/"*.log >/dev/null || fail 'analyzer exit code not logged'
    "$NGSME_TEST_PYTHON" - "$PROJECT" "$MOCK_ROOT/projects/Test project" <<'PY'
from pathlib import Path
import sys
sys.path.insert(0, sys.argv[1])
from ngsme_history import History
root = Path(sys.argv[2])
state = History(root).read(verify=True)[0]
failed = [e for e in state.finished.values() if e['payload']['status'] == 'failed']
assert len(failed) == 1
logs = failed[0]['payload']['execution']['log_artifact_ids']
assert logs and any((root / state.artifacts[aid]['location']['path']).stat().st_size for aid in logs)
PY
    pass 'Corrupt FastQC input preserves ZIP, exit code and immutable stderr in valid history'
}

if [[ ${NGSME_TEST_SCOPE:-all} == analyzer_failure ]]; then
    test_analyzer_failure
    printf '\nAll %s focused checks passed.\n' "$PASS"
    exit 0
fi

if [[ ${NGSME_TEST_SCOPE:-all} != variants ]]; then
bash -n "$PROJECT/ngsme.sh"
pass 'Bash syntax'

new_case existing
add_env 'SRA lab' prefetch fasterq-dump
add_env 'QC lab' fastqc
CALLER_PROBES=(freebayes naive_variant_caller.py speedseq sambamba parallel vawk bgzip tabix run_deepvariant varscan bcftools vardict-java teststrandbias.R var2vcf_valid.pl run_clair3.sh configureStrelkaGermlineWorkflow.py configureStrelkaSomaticWorkflow.py platypus octopus qualimap picard gatk multiqc)
add_env 'caller lab' "${CALLER_PROBES[@]}"
add_env 'trim lab' trimmomatic
add_env 'fastp lab' fastp trim_galore cutadapt bbduk.sh sickle graphmap2 gem-mapper gem-indexer dragen-os hisat-3n hisat-3n-build ngm minimap2 seqmap bwa hisat2 hisat2-build samtools mapme
add_analyzer_env
run_menu
[[ $(creates) == 0 && $(installs) == 0 ]] || fail 'existing environments changed'
contains "$NGSME_HOME/tools.tsv" "$MOCK_ROOT/SRA lab"
contains "$NGSME_HOME/tools.tsv" "$MOCK_ROOT/QC lab"
contains "$NGSME_HOME/tools.tsv" "$MOCK_ROOT/trim lab"
contains "$NGSME_HOME/tools.tsv" "$MOCK_ROOT/fastp lab"
contains "$MOCK_ROOT/output" 'все 35 программ доступны'
[[ $(grep -Fc '[1] Установка софта' "$MOCK_ROOT/output") == 2 ]] || fail 'did not return to menu'
pass 'Reuse existing environments with spaces; return to menu'

new_case missing
add_env 'external MapMe' mapme
printf '#!/bin/sh\necho "mapme %s"\n' "$PREVIOUS_MAPME" > "$MOCK_ROOT/external MapMe/bin/mapme"
run_menu
[[ $("$MOCK_ROOT/external MapMe/bin/mapme" --version) == "mapme $PREVIOUS_MAPME" ]] || fail 'older external MapMe was modified'
[[ $("$NGSME_HOME/envs/ngsme-mapme/bin/mapme" --version) == "mapme $EXPECTED_MAPME" ]] || fail 'bundled MapMe was not selected'
[[ $(creates) == 35 ]] || fail 'missing packages were not created'
[[ $(installs) == 0 ]] || fail 'unexpected install into existing environments'
for package in sra-tools fastqc trimmomatic fastp fastqc-analyzer trim-galore cutadapt bbmap sickle-trim graphmap gem3-mapper dragmap hisat-3n nextgenmap minimap2 seqmap bwa hisat2 samtools freebayes nvc speedseq deepvariant varscan bcftools vardict-java clair3 strelka platypus-variant octopus qualimap picard gatk4 multiqc mapme; do
    contains "$NGSME_HOME/tools.tsv" "$NGSME_HOME/envs/ngsme-$package"
done
contains "$MOCK_ROOT/output" 'все 35 программ доступны'
pass 'Create thirty-five isolated environments and verify commands'
run_menu
[[ $(creates) == 35 && $(installs) == 0 ]] || fail 'repeated run reinstalls working software'
pass 'Idempotent second run'

mapme_prefix="$NGSME_HOME/envs/ngsme-mapme"
printf '#!/bin/sh\necho "mapme %s"\n' "$PREVIOUS_MAPME" > "$mapme_prefix/bin/mapme"
run_menu
[[ $(creates) == 35 && $(installs) == 1 ]] || fail 'older owned MapMe was not upgraded in place'
cmp "$mapme_prefix/libexec/mapme-$EXPECTED_MAPME" "$PROJECT/third_party/mapme/mapme-linux-x86_64"
cmp "$mapme_prefix/bin/mapme" "$PROJECT/third_party/mapme/mapme-launch"
[[ $("$mapme_prefix/bin/mapme" --version) == "mapme $EXPECTED_MAPME" ]] || fail 'upgrade selected older MapMe'
printf '#!/bin/sh\necho "mapme %s"\n' "$EXPECTED_MAPME" > "$mapme_prefix/libexec/mapme-$EXPECTED_MAPME"
run_menu
[[ $(installs) == 2 ]] || fail 'a changed owned MapMe passed only by its banner'
cmp "$mapme_prefix/libexec/mapme-$EXPECTED_MAPME" "$PROJECT/third_party/mapme/mapme-linux-x86_64"
pass 'Upgrade and repair the owned MapMe, preserving the older external environment'

# Keep the NGSMe build and analyzer metadata identical. Only the installed adapter is stale.
"$NGSME_TEST_PYTHON" - "$NGSME_ANALYZER_WHEEL" "$MOCK_ROOT/old.whl" "$EXPECTED_MAPME" "$PREVIOUS_MAPME" <<'PY'
import sys
from zipfile import ZipFile
with ZipFile(sys.argv[1]) as current, ZipFile(sys.argv[2], 'w') as older:
    for name in current.namelist():
        data = current.read(name)
        if name == 'ngsme_history/mapme_adapter.py':
            target = f"VERSION = '{sys.argv[3]}'".encode()
            assert data.count(target) == 1
            data = data.replace(target, f"VERSION = '{sys.argv[4]}'".encode())
        older.writestr(name, data)
PY
analyzer_prefix="$NGSME_HOME/envs/ngsme-fastqc-analyzer"
printf '#!/bin/sh\nexec "$NGSME_TEST_PYTHON" -I "$MOCK_ANALYZER_HELPER" "$NGSME_HOME/envs/ngsme-fastqc-analyzer" "$MOCK_ROOT/old.whl" "$@"\n' > "$analyzer_prefix/bin/python"
run_menu
grep -Fq "найден адаптер MapMe $PREVIOUS_MAPME" "$NGSME_HOME"/logs/*.log || fail 'older adapter was not identified'
[[ $(installs) == 3 ]] || fail 'same-build analyzer wheel was not replaced'
contains "$NGSME_HOME/tools.tsv" $'fastqc-analyzer\tУстановлена'
run_menu
[[ $(installs) == 3 ]] || fail 'matching MapMe adapter was reinstalled'
pass 'Replace an obsolete MapMe adapter even with an unchanged NGSMe build and analyzer package version'

for missing in memory_decision java_policy; do
    "$NGSME_TEST_PYTHON" - "$NGSME_ANALYZER_WHEEL" "$MOCK_ROOT/no-$missing.whl" "$missing" <<'PY'
import sys
from zipfile import ZipFile
with ZipFile(sys.argv[1]) as current, ZipFile(sys.argv[2], 'w') as older:
    for name in current.namelist():
        data = current.read(name)
        if name == 'ngsme_history/resource_manager.py':
            data += f'\ndel {sys.argv[3]}\n'.encode()
        older.writestr(name, data)
PY
    printf '#!/bin/sh\nexec "$NGSME_TEST_PYTHON" -I "$MOCK_ANALYZER_HELPER" "$NGSME_HOME/envs/ngsme-fastqc-analyzer" "$MOCK_ROOT/no-%s.whl" "$@"\n' "$missing" > "$analyzer_prefix/bin/python"
    expected_installs=$(( $(installs) + 1 ))
    run_menu
    grep -Fq "отсутствует функция resource_manager.$missing" "$NGSME_HOME"/logs/*.log || fail "missing $missing was not identified"
    [[ $(installs) == "$expected_installs" ]] || fail "same-version analyzer without $missing was not replaced"
    contains "$NGSME_HOME/tools.tsv" $'fastqc-analyzer\tУстановлена'
    run_menu
    [[ $(installs) == "$expected_installs" ]] || fail "wheel with $missing was reinstalled"
    pass "Replace an analyzer without $missing even when all versions match"
done

if [[ ${NGSME_TEST_SCOPE:-all} == mapme ]]; then
    printf '\nAll %s focused checks passed.\n' "$PASS"
    exit 0
fi

new_case fullscreen_installation
(cd -- "$MOCK_ROOT" && printf '1\n\n0\n' | timeout --kill-after=2s 30s bash -c '
    source "$1"
    init_screen() { FULLSCREEN=1; WIDTH=78; HEIGHT=24; }
    main
' _ "$MOCK_ROOT/ngsme.sh") > "$MOCK_ROOT/output" 2>&1
contains "$MOCK_ROOT/output" 'все 35 программ доступны'
[[ $(creates) == 35 && ! -d $NGSME_HOME/.install.lock ]] || fail 'fullscreen installer did not finish and release its lock'
grep -F 'Команда завершена: Поиск Python + FastQC Analyzer; код 1' "$NGSME_HOME"/logs/*.log >/dev/null || fail 'missing completion marker'
pass 'Fullscreen installer progresses from an instant missing-analyzer search to installation and returns to menu'

new_case mixed
add_env qc fastqc
run_menu
[[ $(creates) == 34 ]] || fail 'only missing packages should be installed'
contains "$NGSME_HOME/tools.tsv" "$MOCK_ROOT/qc"
pass 'Install only the thirty-four missing packages'

new_case partial_sra
add_env 'caller lab' "${CALLER_PROBES[@]}"
add_analyzer_env
add_env incomplete prefetch
add_env other fasterq-dump
add_env qc fastqc trimmomatic fastp trim_galore cutadapt bbduk.sh sickle graphmap2 gem-mapper gem-indexer dragen-os hisat-3n hisat-3n-build ngm minimap2 seqmap bwa hisat2 hisat2-build samtools mapme
run_menu
[[ $(creates) == 1 ]] || fail 'partial SRA installations counted as complete'
contains "$NGSME_HOME/tools.tsv" "$NGSME_HOME/envs/ngsme-sra-tools"
pass 'SRA requires both commands in the same environment'

new_case broken_existing
add_env broken prefetch fasterq-dump fastqc trimmomatic fastp
: > "$MOCK_ROOT/broken/broken"
run_menu
[[ $(creates) == 35 && $(installs) == 0 ]] || fail 'broken external environment was modified'
[[ -f $MOCK_ROOT/broken/broken ]] || fail 'external environment was changed'
pass 'Broken external software is replaced in private environments'

new_case path_leak
add_env unrelated
mkdir -p "$MOCK_ROOT/path-bin"
for cmd in prefetch fasterq-dump fastqc trimmomatic fastp; do
    printf '#!/usr/bin/env bash\nexit 0\n' > "$MOCK_ROOT/path-bin/$cmd"
    chmod +x "$MOCK_ROOT/path-bin/$cmd"
done
ORIGINAL_PATH=$PATH
export PATH="$MOCK_ROOT/path-bin:$PATH"
run_menu
export PATH=$ORIGINAL_PATH
[[ $(creates) == 35 ]] || fail 'inherited PATH produced false positives'
pass 'Ignore tools inherited from the outer PATH'

new_case installation_failure
export MOCK_FAIL_PACKAGE=fastqc
run_menu
[[ $(creates) == 35 ]] || fail 'failure prevented subsequent installs'
contains "$NGSME_HOME/tools.tsv" $'fastqc\tОШИБКА'
contains "$NGSME_HOME/tools.tsv" $'trimmomatic\tУстановлена'
contains "$MOCK_ROOT/output" 'Программ с ошибками: 1 из 35'
grep -l 'Simulated network/solver error' "$NGSME_HOME"/logs/*.log >/dev/null || fail 'error not logged'
pass 'Installation failure is logged and other installations continue'

new_case failed_probe
export MOCK_BAD_PACKAGE=fastqc
run_menu
contains "$NGSME_HOME/tools.tsv" $'fastqc\tОШИБКА'
contains "$MOCK_ROOT/output" 'Программ с ошибками: 1 из 35'
export MOCK_BAD_PACKAGE=
run_menu
[[ $(creates) == 35 && $(installs) == 1 ]] || fail 'broken private environment was not repaired'
contains "$MOCK_ROOT/output" 'все 35 программ доступны'
pass 'Reject successful installation with failed probe; repair owned environment'

new_case malformed_json
export MOCK_JSON_BAD=1
run_menu
[[ $(creates) == 0 ]] || fail 'installation after invalid environment listing'
contains "$MOCK_ROOT/output" 'Не удалось прочитать окружения conda'
[[ ! -f $NGSME_HOME/tools.tsv ]] || fail 'false inventory after failed scan'
pass 'Malformed JSON prevents unsafe fallback installation'

new_case failed_listing
export MOCK_ENV_FAIL=1
run_menu
[[ $(creates) == 0 ]] || fail 'installation after failed environment listing'
contains "$MOCK_ROOT/output" 'Не удалось прочитать окружения conda'
pass 'Conda enumeration errors stop preparation'

new_case conda_absent
export NGSME_CONDA_EXE="$MOCK_ROOT/no-conda"
run_menu
contains "$MOCK_ROOT/output" 'Conda не найдена'
pass 'Missing conda explains the prerequisite and returns to menu'

new_case collision
mkdir -p "$NGSME_HOME/envs/ngsme-fastqc/conda-meta"
: > "$NGSME_HOME/envs/ngsme-fastqc/conda-meta/history"
run_menu
[[ $(creates) == 34 && $(installs) == 0 ]] || fail 'unowned prefix was modified'
contains "$NGSME_HOME/tools.tsv" $'fastqc\tОШИБКА'
pass 'Refuse to modify an unowned environment at a reserved path'

new_case interrupted_creation
mkdir -p "$NGSME_HOME/envs/ngsme-fastqc"
: > "$NGSME_HOME/envs/ngsme-fastqc.ngsme-owner"
printf 'keep\n' > "$NGSME_HOME/envs/ngsme-fastqc/partial"
run_menu
contains "$NGSME_HOME/tools.tsv" 'ngsme-fastqc-retry-'
contains "$NGSME_HOME/envs/ngsme-fastqc/partial" keep
pass 'Interrupted creation uses a new prefix and preserves previous files'

new_case locked
mkdir -p "$NGSME_HOME/.install.lock"
printf '1\n\n0\n' | bash "$MOCK_ROOT/ngsme.sh" > "$MOCK_ROOT/output" 2>&1
[[ -d $NGSME_HOME/.install.lock ]] || fail 'removed lock owned by another instance'
[[ $(creates) == 0 ]] || fail 'installation despite lock'
contains "$MOCK_ROOT/output" 'Подготовка уже запущена'
pass 'Respect an existing installation lock'

new_case menu
run_menu $'9\n0\n'
contains "$MOCK_ROOT/output" 'Выберите 1'
[[ ! -d $NGSME_HOME ]] || fail 'menu alone should not create data'
bash "$MOCK_ROOT/ngsme.sh" < /dev/null > "$MOCK_ROOT/output" 2>&1
[[ ! -d $NGSME_HOME ]] || fail 'EOF should exit without side effects'
pass 'Invalid choice, clean exit and EOF'

# Inspect the actual ANSI frame at the minimum supported terminal size.
bash -c 'source "$1"; FULLSCREEN=1; WIDTH=78; HEIGHT=24; show_menu' \
    _ "$MOCK_ROOT/ngsme.sh" > "$MOCK_ROOT/frame.ansi"
"$NGSME_TEST_PYTHON" "$PROJECT/tests/check_screen.py" "$MOCK_ROOT/frame.ansi"
pass 'Full-screen frame, large title, bottom menu and intact borders'

new_case new_project
run_menu $'2\nMy project\n\n0\n0\n'
[[ -d $MOCK_ROOT/projects/'My project'/FastQ ]] || fail 'project or FastQ not created'
[[ -d $MOCK_ROOT/projects/'My project'/FASTA ]] || fail 'FASTA reference directory not created'
[[ -d $MOCK_ROOT/projects/'My project'/BAM ]] || fail 'BAM input directory not created'
contains "$MOCK_ROOT/output" 'Положите исходные FASTQ данные'
contains "$MOCK_ROOT/output" 'Референсы для картирования положите в FASTA'
contains "$MOCK_ROOT/output" 'ПРОЕКТ: My project'
[[ ! -d $NGSME_HOME ]] || fail 'new project unnecessarily requires conda'
pass 'Create project with spaces, show data folder, open project menu'
printf 'keep\n' > "$MOCK_ROOT/projects/My project/keep"
run_menu $'2\nMy project\n0\n0\n'
contains "$MOCK_ROOT/output" 'Такое имя уже занято'
contains "$MOCK_ROOT/projects/My project/keep" keep
pass 'Duplicate project preserves existing data'

new_case invalid_name
run_menu $'2\n../escape\n0\n0\n'
contains "$MOCK_ROOT/output" 'Некорректное имя проекта'
[[ ! -d $MOCK_ROOT/escape && ! -d $MOCK_ROOT/projects ]] || fail 'path traversal accepted'
pass 'Reject project path traversal and support cancellation'

new_case empty_projects
run_menu $'3\n\n0\n'
contains "$MOCK_ROOT/output" 'Проектов пока нет'
pass 'Empty project list returns to main menu'

new_case project_list
mkdir -p "$MOCK_ROOT/projects/Alpha" "$MOCK_ROOT/projects/Beta"
printf 'not a project\n' > "$MOCK_ROOT/projects/a-file"
run_menu $'3\n2\n0\n0\n0\n'
contains "$MOCK_ROOT/output" '[1] Alpha'
contains "$MOCK_ROOT/output" '[2] Beta'
contains "$MOCK_ROOT/output" 'ПРОЕКТ: Beta'
[[ -d $MOCK_ROOT/projects/Beta/FastQ ]] || fail 'existing directory cannot become a project'
pass 'List directories only and open selected project by number'

new_case pagination
for i in $(seq -w 1 14); do mkdir -p "$MOCK_ROOT/projects/Project$i"; done
run_menu $'3\n>\n14\n0\n0\n0\n'
contains "$MOCK_ROOT/output" '[14] Project14'
contains "$MOCK_ROOT/output" 'ПРОЕКТ: Project14'
pass 'Paginate long project lists with stable numeric selection'



new_case sra_paired
project_fixture
run_menu $'3\n1\n1\nsrr123456\n\n0\n0\n0\n'
for name in SRR123456 SRR123456_1 SRR123456_2; do
    [[ -s $MOCK_ROOT/projects/'Test project'/FastQ/$name.fastq ]] || fail 'missing paired/unpaired FASTQ'
done
[[ -s $MOCK_ROOT/projects/'Test project'/SRA/SRR123456/SRR123456.sra ]] || fail 'SRA cache missing'
contains "$MOCK_ROOT/output" 'Готово: SRR123456, файлов FASTQ: 3'
[[ $(ngs_count prefetch) == 1 && $(ngs_count fasterq-dump) == 1 ]] || fail 'download/convert sequence'
[[ ! -d $MOCK_ROOT/projects/'Test project'/.ngsme.lock ]] || fail 'project lock leaked'
pass 'Download run, convert paired and unpaired reads, preserve SRA cache'
original=$(cksum "$MOCK_ROOT/projects/Test project/FastQ/SRR123456_1.fastq")
run_menu $'3\n1\n1\nSRR123456\n\n0\n0\n0\n'
[[ $(ngs_count prefetch) == 1 && $(cksum "$MOCK_ROOT/projects/Test project/FastQ/SRR123456_1.fastq") == "$original" ]] || fail 'duplicate download modified reads'
contains "$MOCK_ROOT/output" 'уже есть'
pass 'Repeated accession does not overwrite source data'

new_case sra_single
project_fixture
export MOCK_SRA_LAYOUT=SE
run_menu $'3\n1\n1\nERR123456\n\n0\n0\n0\n'
[[ -s $MOCK_ROOT/projects/'Test project'/FastQ/ERR123456.fastq ]] || fail 'single-end output missing'
contains "$MOCK_ROOT/output" 'файлов FASTQ: 1'
pass 'Single-end run is supported'

new_case nested_sra_cache
add_env 'NGS tools' prefetch fasterq-dump fastqc
cached_project="$MOCK_ROOT/projects/еуtest_pr"
cached_directory="$cached_project/SRA/SRR41426790/SRR41426790"
mkdir -p "$cached_project/FastQ" "$cached_directory"
printf 'already downloaded SRA\n' > "$cached_directory/SRR41426790.sra"
original=$(cksum "$cached_directory/SRR41426790.sra")
run_menu $'3\n1\n1\nSRR41426790\n\n0\n0\n0\n'
[[ -s $cached_project/FastQ/SRR41426790_1.fastq ]] || fail 'nested SRA cache was not converted'
[[ $(cksum "$cached_directory/SRR41426790.sra") == "$original" ]] || fail 'cached SRA was replaced'
[[ ! -e $cached_project/SRA/SRR41426790/SRR41426790.sra ]] || fail 'duplicate SRA was downloaded'
contains "$MOCK_ROOT/ngs-calls.tsv" "$cached_directory"
contains "$MOCK_ROOT/output" 'Готово: SRR41426790'
grep -F 'Using existing SRA file' "$cached_project"/logs/sra-*.log >/dev/null || fail 'existing cache not reused'
grep -F "Каталог для fasterq-dump: $cached_directory" "$cached_project"/logs/sra-*.log >/dev/null || fail 'resolved location not logged'
pass 'Regression: reuse nested SRR41426790 cache in a Cyrillic project'

new_case sralite_cache
project_fixture
cached_directory="$MOCK_ROOT/projects/Test project/SRA/ERR123456"
mkdir -p "$cached_directory"
printf 'already downloaded SRA Lite\n' > "$cached_directory/ERR123456.sralite"
run_menu $'3\n1\n1\nERR123456\n\n0\n0\n0\n'
[[ -s $MOCK_ROOT/projects/'Test project'/FastQ/ERR123456_1.fastq ]] || fail 'SRA Lite cache not found'
pass 'Resolve an existing SRA Lite file as well as normal SRA'

new_case missing_download_output
project_fixture
export MOCK_PREFETCH_MISSING=1
run_menu $'3\n1\n1\nSRR123456\n\n0\n0\n0\n'
contains "$MOCK_ROOT/output" 'читаемый непустой файл SRA не найден'
[[ $(ngs_count fasterq-dump) == 0 ]] || fail 'conversion launched without a downloaded file'
export MOCK_PREFETCH_MISSING=0 MOCK_PREFETCH_EMPTY=1
run_menu $'3\n1\n1\nSRR123456\n\n0\n0\n0\n'
contains "$MOCK_ROOT/output" 'читаемый непустой файл SRA не найден'
[[ $(ngs_count fasterq-dump) == 0 ]] || fail 'conversion launched on an empty SRA file'
pass 'Reject successful prefetch without a readable nonempty SRA file'

new_case sra_invalid
project_fixture
run_menu $'3\n1\n1\nSRP123\n0\n0\n0\n0\n'
contains "$MOCK_ROOT/output" 'Нужен Run ID'
[[ ! -f $MOCK_ROOT/ngs-calls.tsv ]] || fail 'invalid accession reached a tool'
pass 'Reject study IDs before running SRA Toolkit'

new_case sra_failure
project_fixture
export MOCK_SRA_FAIL=1
run_menu $'3\n1\n1\nDRR123456\n\n0\n0\n0\n'
contains "$MOCK_ROOT/output" 'Ошибка загрузки SRA'
[[ $(ngs_count fasterq-dump) == 0 ]] || fail 'conversion ran after failed download'
export MOCK_SRA_FAIL=0
run_menu $'3\n1\n1\nDRR123456\n\n0\n0\n0\n'
[[ -s $MOCK_ROOT/projects/'Test project'/FastQ/DRR123456_1.fastq ]] || fail 'retry failed'
pass 'Network failure stops conversion; a later retry completes'

new_case conversion_failure
project_fixture
export MOCK_CONVERT_FAIL=1
run_menu $'3\n1\n1\nSRR123456\n\n0\n0\n0\n'
contains "$MOCK_ROOT/output" 'Ошибка преобразования'
[[ ! -e $MOCK_ROOT/projects/'Test project'/FastQ/SRR123456_1.fastq ]] || fail 'partial conversion published'
export MOCK_CONVERT_FAIL=0 MOCK_CONVERT_EMPTY=1
run_menu $'3\n1\n1\nSRR123456\n\n0\n0\n0\n'
contains "$MOCK_ROOT/output" 'не создало непустых FASTQ'
pass 'Keep failed or empty conversion out of the input data folder'

new_case shortened_extension
project_fixture
export MOCK_FASTQ_EXTENSION=fas
run_menu $'3\n1\n1\nSRR41426790\n\n0\n0\n0\n'
[[ -s $MOCK_ROOT/projects/'Test project'/FastQ/SRR41426790_1.fastq ]] || fail 'short extension was not normalized'
[[ -s $MOCK_ROOT/projects/'Test project'/FastQ/SRR41426790_2.fastq ]] || fail 'second mate was lost'
contains "$MOCK_ROOT/output" 'Готово: SRR41426790'
pass 'Validate FASTQ content and normalize truncated .fas extensions'

new_case fasta_is_not_fastq
project_fixture
export MOCK_FASTQ_EXTENSION=fas MOCK_CONVERT_BAD_FORMAT=1
run_menu $'3\n1\n1\nSRR41426790\n\n0\n0\n0\n'
contains "$MOCK_ROOT/output" 'Проверка FASTQ не пройдена'
[[ ! -e $MOCK_ROOT/projects/'Test project'/FastQ/SRR41426790_1.fastq ]] || fail 'FASTA was mislabeled as FASTQ'
pass 'Reject real FASTA content despite a .fas filename and zero exit code'

new_case read_count_mismatch
project_fixture
export MOCK_WRITTEN_COUNT=4
run_menu $'3\n1\n1\nSRR123456\n\n0\n0\n0\n'
contains "$MOCK_ROOT/output" 'Проверка FASTQ не пройдена'
[[ ! -e $MOCK_ROOT/projects/'Test project'/FastQ/SRR123456_1.fastq ]] || fail 'incomplete output published'
pass 'Check total output reads against fasterq-dump statistics'

recovery_fixture() {
    new_case "$1"
    project_fixture
    saved_stage="$MOCK_ROOT/projects/Test project/SRA/.convert-SRR41426790.R1Pqhe"
    mkdir -p "$saved_stage/fastq" "$saved_stage/tmp" "$MOCK_ROOT/projects/Test project/logs"
    write_reads "$saved_stage/fastq/SRR41426790_1.fas"
    write_reads "$saved_stage/fastq/SRR41426790_2.fas"
    printf 'NGSMe 0.2.1\nВременный каталог: %s\n=== 2026-10-29 17:27:21 | Преобразование SRR41426790 в FASTQ ===\nreads written   : 2\nПреобразование не создало непустых FASTQ. См. журнал.\n' \
        "$saved_stage" > "$MOCK_ROOT/projects/Test project/logs/sra-20261029-172714-old.log"
}

recovery_fixture recover_success
original=$(cksum < "$saved_stage/fastq/SRR41426790_1.fas")
run_menu $'3\n1\n1\nSRR41426790\n\n0\n0\n0\n'
contains "$MOCK_ROOT/output" 'Готово: SRR41426790'
[[ ! -f $MOCK_ROOT/ngs-calls.tsv ]] || fail 'recovery downloaded or converted data again'
[[ $(cksum < "$MOCK_ROOT/projects/Test project/FastQ/SRR41426790_1.fastq") == "$original" ]] || fail 'recovery changed reads'
pass 'Recover completed 0.2.1 conversion without downloading or converting again'

recovery_fixture recover_truncated
printf '@second\nACGT\n+\n' >> "$saved_stage/fastq/SRR41426790_2.fas"
run_menu $'3\n1\n1\nSRR41426790\n\n0\n0\n0\n'
contains "$MOCK_ROOT/output" 'Проверка FASTQ не пройдена'
[[ -s $saved_stage/fastq/SRR41426790_1.fas && -s $saved_stage/fastq/SRR41426790_2.fas ]] || fail 'failed recovery moved files'
[[ ! -e $MOCK_ROOT/projects/'Test project'/FastQ/SRR41426790_1.fastq ]] || fail 'published part of an invalid set'
pass 'Recovery validates all records and preserves every file on failure'

new_case fastqc
project_fixture
write_reads "$MOCK_ROOT/projects/Test project/FastQ/sample one.fastq"
write_reads "$MOCK_ROOT/projects/Test project/FastQ/sample2.fq"
write_reads "$MOCK_ROOT/reads"
gzip -c "$MOCK_ROOT/reads" > "$MOCK_ROOT/projects/Test project/FastQ/sample3.fastq.gz"
gzip -c "$MOCK_ROOT/reads" > "$MOCK_ROOT/projects/Test project/FastQ/sample4.fq.gz"
printf 'ignore\n' > "$MOCK_ROOT/projects/Test project/FastQ/notes.txt"
mkdir "$MOCK_ROOT/projects/Test project/FastQ/subfolder.fastq"
original=$(cksum "$MOCK_ROOT/projects/Test project/FastQ/sample one.fastq")
run_menu $'3\n1\n2\n1\n\n0\n0\n0\n'
for sample in 'sample one' sample2 sample3 sample4; do
    for ext in html zip; do
        [[ -s $MOCK_ROOT/projects/'Test project'/FastQC/${sample}_fastqc.$ext ]] || fail 'report not saved'
    done
done
[[ $(ngs_count fastqc) == 4 ]] || fail 'wrong FASTQ file selection'
[[ $(cksum "$MOCK_ROOT/projects/Test project/FastQ/sample one.fastq") == "$original" ]] || fail 'FastQC modified input'
contains "$MOCK_ROOT/output" 'FastQC завершён: файлов 4'
pass 'FastQC processes four input extensions and saves HTML/ZIP reports'

new_case fastqc_failure
project_fixture
write_reads "$MOCK_ROOT/projects/Test project/FastQ/a_bad.fastq"
write_reads "$MOCK_ROOT/projects/Test project/FastQ/b_good.fastq"
mkdir -p "$MOCK_ROOT/projects/Test project/FastQC"
printf 'previous report\n' > "$MOCK_ROOT/projects/Test project/FastQC/a_bad_fastqc.html"
export MOCK_FASTQC_FAIL=a_bad.fastq
run_menu $'3\n1\n2\n1\n\n0\n0\n0\n'
contains "$MOCK_ROOT/output" 'успешно 1 из 2; ошибок: 1'
contains "$MOCK_ROOT/projects/Test project/FastQC/a_bad_fastqc.html" 'previous report'
[[ -s $MOCK_ROOT/projects/'Test project'/FastQC/b_good_fastqc.html ]] || fail 'later sample not processed'
export MOCK_FASTQC_FAIL= MOCK_FASTQC_EMPTY=a_bad.fastq
run_menu $'3\n1\n2\n1\n\n0\n0\n0\n'
contains "$MOCK_ROOT/output" 'успешно 1 из 2; ошибок: 1'
contains "$MOCK_ROOT/projects/Test project/FastQC/a_bad_fastqc.html" 'previous report'
pass 'FastQC continues after failure; missing new outputs cannot reuse old success'

new_case ambiguous_reports
project_fixture
write_reads "$MOCK_ROOT/projects/Test project/FastQ/sample.fastq"
write_reads "$MOCK_ROOT/projects/Test project/FastQ/sample.fq"
run_menu $'3\n1\n2\n1\n\n0\n0\n0\n'
contains "$MOCK_ROOT/output" 'Совпадают имена отчётов'
[[ ! -f $MOCK_ROOT/ngs-calls.tsv ]] || fail 'report collision not detected in advance'
pass 'Detect output filename collisions before processing'

new_case no_reads
project_fixture
run_menu $'3\n1\n2\n1\n\n0\n0\n0\n'
contains "$MOCK_ROOT/output" 'В FastQ нет данных'
[[ ! -f $MOCK_ROOT/ngs-calls.tsv ]] || fail 'empty input launched FastQC'
pass 'Empty FastQ directory has a useful message'

new_case tool_missing
mkdir -p "$MOCK_ROOT/projects/Test project/FastQ"
write_reads "$MOCK_ROOT/projects/Test project/FastQ/sample.fastq"
run_menu $'3\n1\n2\n1\n\n0\n0\n0\n'
contains "$MOCK_ROOT/output" 'FastQC недоступен'
[[ $(creates) == 0 ]] || fail 'processing unexpectedly installs software'
pass 'Missing analysis tool directs user to software installation'

new_case project_locked
project_fixture
mkdir "$MOCK_ROOT/projects/Test project/.ngsme.lock"
run_menu $'3\n1\n2\n1\n\n0\n0\n0\n'
contains "$MOCK_ROOT/output" 'Проект занят другой операцией'
[[ -d $MOCK_ROOT/projects/'Test project'/.ngsme.lock ]] || fail 'removed another process lock'
pass 'Concurrent operations on the same project are blocked'

new_case relative_conda
project_fixture
write_reads "$MOCK_ROOT/projects/Test project/FastQ/sample.fastq"
export NGSME_CONDA_EXE=./conda
run_menu $'3\n1\n2\n1\n\n0\n0\n0\n'
[[ -s $MOCK_ROOT/projects/'Test project'/FastQC/sample_fastqc.html ]] || fail 'relative conda path broke after changing to project directory'
pass 'Resolve a relative conda executable before changing directories'

new_case unicode_name
run_menu $'2\nПроект тест\n\n0\n0\n'
[[ -d $MOCK_ROOT/projects/'Проект тест'/FastQ ]] || fail 'Unicode project name not supported'
pass 'Cyrillic project name'

bash -c 'source "$1"; FULLSCREEN=1; WIDTH=78; HEIGHT=24; CURRENT_PROJECT="$2/Test project"; show_project_menu' \
    _ "$MOCK_ROOT/ngsme.sh" "$MOCK_ROOT/projects" > "$MOCK_ROOT/project-frame.ansi"
"$NGSME_TEST_PYTHON" "$PROJECT/tests/check_screen.py" "$MOCK_ROOT/project-frame.ansi" project
pass 'Project actions and borders fit the 80x24 terminal'

new_case selected_file
project_fixture
for name in a b; do write_reads "$MOCK_ROOT/projects/Test project/FastQ/$name.fastq"; done
run_menu $'3\n1\n4\n-\n2\n0\n2\n1\n\n0\n0\n0\n0\n'
[[ $(ngs_count fastqc) == 1 ]] || fail 'FastQC ignored the file selection'
[[ -s $MOCK_ROOT/projects/'Test project'/FastQC/b_fastqc.html && ! -e $MOCK_ROOT/projects/'Test project'/FastQC/a_fastqc.html ]] || fail 'wrong file selected'
pass 'Select an individual FASTQ for the next FastQC operation'

new_case selected_directory
project_fixture
mkdir -p "$MOCK_ROOT/projects/Test project/FastQ/Trimmed/nested"
write_reads "$MOCK_ROOT/projects/Test project/FastQ/Trimmed/a.fastq"
write_reads "$MOCK_ROOT/projects/Test project/FastQ/Trimmed/nested/b.fq"
write_reads "$MOCK_ROOT/projects/Test project/FastQ/raw.fastq"
# Pick one child, then its parent. The parent includes both files exactly once.
run_menu $'3\n1\n4\n-\n2\n1\n0\n2\n1\n\n0\n0\n0\n0\n'
[[ $(ngs_count fastqc) == 2 ]] || fail 'directory selection did not recurse/deduplicate'
[[ ! -e $MOCK_ROOT/projects/'Test project'/FastQC/raw_fastqc.html ]] || fail 'unselected raw input processed'
pass 'Select a directory recursively, including Trimmed, without duplicate reads'

new_case empty_selection
project_fixture
write_reads "$MOCK_ROOT/projects/Test project/FastQ/a.fastq"
run_menu $'3\n1\n4\n-\n0\n2\n1\n\n0\n0\n0\n0\n'
contains "$MOCK_ROOT/output" 'выбор пуст'
[[ ! -f $MOCK_ROOT/ngs-calls.tsv ]] || fail 'empty selection fell back to all reads'
pass 'An explicit empty selection never processes all files'

new_case selection_pagination
project_fixture
for i in {01..14}; do write_reads "$MOCK_ROOT/projects/Test project/FastQ/sample$i.fastq"; done
run_menu $'3\n1\n4\n-\n>\n>\n14\n0\n2\n1\n\n0\n0\n0\n0\n'
[[ $(ngs_count fastqc) == 1 && -s $MOCK_ROOT/projects/'Test project'/FastQC/sample14_fastqc.html ]] || fail 'selection pagination broken'
pass 'Paginate read files with stable numbers'

new_case selection_reset
project_fixture
for name in a b; do write_reads "$MOCK_ROOT/projects/Test project/FastQ/$name.fastq"; done
run_menu $'3\n1\n4\n-\n2\n0\n0\n1\n2\n1\n\n0\n0\n0\n0\n'
[[ $(ngs_count fastqc) == 2 ]] || fail 'selection leaked across project visits'
pass 'Reopening a project restores the default input selection'



for entry in '3 trim-galore trim_galore' '4 cutadapt cutadapt' '5 bbduk bbduk.sh' '6 sickle-trim sickle'; do
    read -r menu tool command <<< "$entry"
    for mode in 1 2; do
        new_case "new-$tool-$mode"
        trim_fixture
        run_menu "$(printf '3\n1\n3\n%s\n%s\n1\n\n0\n0\n0\n0\n' "$menu" "$mode")"$'\n'
        contains "$MOCK_ROOT/output" "$tool: готово"
        expected=1; [[ $mode != 1 ]] || expected=2
        [[ $(ngs_count "$command") == "$expected" ]] || fail "$tool mode $mode command count"
        [[ -d $trim_root/$tool && ! -d $trim_root/.ngsme.lock ]] || fail "$tool outputs or lock"
        pass "$tool: menu execution, reports and history in mode $mode"
    done
    new_case "new-$tool-failure"
    trim_fixture
    export MOCK_TRIM_FAIL=1
    run_menu "$(printf '3\n1\n3\n%s\n2\n1\n\n0\n0\n0\n0\n' "$menu")"$'\n'
    contains "$MOCK_ROOT/output" 'Ошибка триммирования'
    [[ $(find "$trim_root/FastQ/Trimmed" -mindepth 1 -maxdepth 1 -type d ! -name '.*' | wc -l) == 0 ]] || fail "$tool published failed run"
    pass "$tool: failed execution preserves staging without false success"
done

new_case fastp_pe
trim_fixture
original=$(cksum "$trim_root/FastQ/sample_R1.fastq")
run_menu $'3\n1\n3\n1\n2\n1\n\n0\n0\n0\n0\n'
contains "$MOCK_ROOT/output" 'fastp: готово, наборов 1'
[[ $(ngs_count fastp) == 1 ]] || fail 'PE files processed as independent reads'
[[ $(find "$trim_root/FastQ/Trimmed" -name '*.fastq.gz' | wc -l) == 4 ]] || fail 'paired/unpaired outputs missing'
[[ $(find "$trim_root/fastp" -name '*.html' | wc -l) == 1 && $(find "$trim_root/fastp" -name '*.json' | wc -l) == 1 ]] || fail 'fastp reports missing'
[[ $(cksum "$trim_root/FastQ/sample_R1.fastq") == "$original" ]] || fail 'trim modified source reads'
[[ ! -d $trim_root/.ngsme.lock ]] || fail 'trimming leaked project lock'
pass 'fastp PE writes compressed pairs, unpaired reads, HTML and JSON; preserves inputs'
run_menu $'3\n1\n3\n1\n2\n1\n\n0\n0\n0\n0\n'
[[ $(find "$trim_root/FastQ/Trimmed" -mindepth 1 -maxdepth 1 -type d ! -name '.*' | wc -l) == 2 ]] || fail 'repeated trimming overwrote previous results'
pass 'Repeated trimming saves a separate run and excludes previous output by default'

new_case fastp_selected_se
trim_fixture
run_menu $'3\n1\n4\n-\n2\n0\n3\n1\n1\n1\n\n0\n0\n0\n0\n'
contains "$MOCK_ROOT/output" 'fastp: готово, наборов 1'
[[ $(ngs_count fastp) == 1 ]] || fail 'trimming ignored selection'
contains "$trim_root"/FastQ/Trimmed/*/inputs.tsv 'sample_R2.fastq'
[[ $(find "$trim_root/FastQ/Trimmed" -name '*.fastq.gz' | wc -l) == 1 ]] || fail 'wrong SE output count'
pass 'fastp SE respects the same explicit file selection as FastQC'

new_case trimmomatic_pe
trim_fixture
run_menu $'3\n1\n3\n2\n2\n1\n\n0\n0\n0\n0\n'
contains "$MOCK_ROOT/output" 'trimmomatic: готово, наборов 1'
[[ $(ngs_count trimmomatic) == 1 && $(find "$trim_root/FastQ/Trimmed" -name '*.fastq.gz' | wc -l) == 4 ]] || fail 'Trimmomatic PE failed'
[[ $(find "$trim_root/trimmomatic" -name '*.summary.txt' | wc -l) == 1 ]] || fail 'Trimmomatic summary missing'
pass 'Trimmomatic PE receives correctly ordered paired/unpaired outputs'

new_case trimmomatic_se
trim_fixture
run_menu $'3\n1\n3\n2\n1\n1\n\n0\n0\n0\n0\n'
contains "$MOCK_ROOT/output" 'trimmomatic: готово, наборов 2'
[[ $(ngs_count trimmomatic) == 2 ]] || fail 'Trimmomatic SE did not process each selected file'
pass 'Trimmomatic SE handles multiple selected inputs'

new_case manual_pair
trim_fixture
mv "$trim_root/FastQ/sample_R1.fastq" "$trim_root/FastQ/forward.fastq"
mv "$trim_root/FastQ/sample_R2.fastq" "$trim_root/FastQ/reverse.fastq"
run_menu $'3\n1\n3\n1\n2\n2\n1\n\n0\n0\n0\n0\n'
contains "$MOCK_ROOT/output" 'fastp: готово, наборов 1'
contains "$trim_root"/FastQ/Trimmed/*/inputs.tsv $'reverse.fastq\t'
pass 'Unknown filenames require the user to identify R1 explicitly'

new_case pair_mismatch
trim_fixture
printf '@different_read\nACGT\n+\nIIII\n' > "$trim_root/FastQ/sample_R2.fastq"
run_menu $'3\n1\n3\n1\n2\n1\n\n0\n0\n0\n0\n'
contains "$MOCK_ROOT/output" 'пары R1/R2 не прошли проверку'
[[ ! -f $MOCK_ROOT/ngs-calls.tsv ]] || fail 'mismatched pairs reached trimmer'
pass 'Read IDs and order are checked before paired-end trimming'

new_case orphan_input
trim_fixture
write_reads "$trim_root/FastQ/unpaired.fastq"
run_menu $'3\n1\n3\n1\n2\n\n0\n0\n0\n0\n'
contains "$MOCK_ROOT/output" 'Пары не определены'
[[ ! -f $MOCK_ROOT/ngs-calls.tsv ]] || fail 'incomplete batch silently dropped orphans'
pass 'A paired batch cannot silently discard unmatched selected inputs'

for problem in FAIL MISSING BAD NO_REPORT; do
    new_case "trim_error_$problem"
    trim_fixture
    export "MOCK_TRIM_$problem=1"
    run_menu $'3\n1\n3\n1\n2\n1\n\n0\n0\n0\n0\n'
    [[ $(find "$trim_root/FastQ/Trimmed" -mindepth 1 -maxdepth 1 -type d ! -name '.*' | wc -l) == 0 ]] || fail 'invalid trimming results published'
    [[ $(find "$trim_root/FastQ/Trimmed" -mindepth 1 -maxdepth 1 -type d -name '.*' | wc -l) == 1 ]] || fail 'failed outputs not preserved'
    ! grep -Fq 'fastp: готово' "$MOCK_ROOT/output" || fail 'false trimming success'
    pass "Trimming error $problem preserves staging and does not publish incomplete output"
done

new_case all_filtered
trim_fixture
export MOCK_TRIM_EMPTY=1
run_menu $'3\n1\n3\n1\n2\n1\n\n0\n0\n0\n0\n'
contains "$MOCK_ROOT/output" 'fastp: готово, наборов 1'
pass 'Valid empty gzip outputs are accepted when all reads were filtered'

new_case trim_missing_tool
project_fixture
write_reads "$MOCK_ROOT/projects/Test project/FastQ/reads.fastq"
run_menu $'3\n1\n3\n1\n1\n1\n\n0\n0\n0\n0\n'
contains "$MOCK_ROOT/output" 'fastp недоступен'
[[ $(creates) == 0 && ! -f $MOCK_ROOT/ngs-calls.tsv ]] || fail 'trimming installed software without menu action'
pass 'Missing fastp directs the user to installation'

new_case gzip_unicode_trimming
trim_fixture
mv "$trim_root" "$MOCK_ROOT/projects/Проект тест"
trim_root="$MOCK_ROOT/projects/Проект тест"
gzip "$trim_root/FastQ/sample_R1.fastq" "$trim_root/FastQ/sample_R2.fastq"
mv "$trim_root/FastQ/sample_R1.fastq.gz" "$trim_root/FastQ/образец_R1_001.fq.gz"
mv "$trim_root/FastQ/sample_R2.fastq.gz" "$trim_root/FastQ/образец_R2_001.fq.gz"
run_menu $'3\n1\n3\n1\n2\n1\n\n0\n0\n0\n0\n'
contains "$MOCK_ROOT/output" 'fastp: готово, наборов 1'
[[ $(ngs_count fastp) == 1 ]] || fail 'compressed lane pairs not identified'
contains "$trim_root"/FastQ/Trimmed/*/inputs.tsv 'образец_R1_001.fq.gz'
pass 'Compressed PE reads with lane suffixes and Cyrillic project/file names'

new_case duplicate_trim_basenames
trim_fixture
mkdir -p "$trim_root/FastQ/group/sub"
cp "$trim_root/FastQ/sample_R1.fastq" "$trim_root/FastQ/group/same.fastq"
cp "$trim_root/FastQ/sample_R1.fastq" "$trim_root/FastQ/group/sub/same.fastq"
run_menu $'3\n1\n4\n-\n1\n0\n3\n1\n1\n1\n\n0\n0\n0\n0\n'
contains "$MOCK_ROOT/output" 'fastp: готово, наборов 2'
[[ $(find "$trim_root/FastQ/Trimmed" -name '*.fastq.gz' | wc -l) == 2 ]] || fail 'identical basenames collided'
pass 'Identical input basenames in different folders get distinct trimming outputs'

# Render all newly changed screens at the minimum supported terminal size.
for screen in selection trimming installation; do
    bash -c '
        source "$1"
        FULLSCREEN=1; WIDTH=78; HEIGHT=24; CURRENT_PROJECT="$2"
        case "$3" in
            selection) select_targets </dev/null ;;
            trimming) trimming_menu </dev/null ;;
            installation) show_installation ;;
        esac
    ' _ "$MOCK_ROOT/ngsme.sh" "$trim_root" "$screen" > "$MOCK_ROOT/$screen.ansi"
    "$NGSME_TEST_PYTHON" "$PROJECT/tests/check_screen.py" "$MOCK_ROOT/$screen.ansi" "$screen"
done
pass 'Selection, trimming and paginated nineteen-program installation fit the 80x24 frame'

new_case analyzer_after_fastqc
project_fixture
write_reads "$MOCK_ROOT/projects/Test project/FastQ/reads one.fastq"
export NGSME_ANALYZER_AUTO=1
run_menu $'3\n1\n2\n1\n1\n\n0\n0\n0\n'
contains "$MOCK_ROOT/output" 'FastQC завершён: файлов 1'
contains "$MOCK_ROOT/output" '[NOT_INDICATED]'
contains "$MOCK_ROOT/output" 'Заключений сохранено: 1; ошибок анализатора: 0'
analysis=$(find "$MOCK_ROOT/projects/Test project/FastQC/Analysis" -name 'analysis.json' -print -quit)
[[ -s $analysis ]] || fail 'FastQC Analyzer JSON missing'
"$NGSME_TEST_PYTHON" -c 'import json,sys; x=json.load(open(sys.argv[1],encoding="utf-8")); assert x["preprocessing_plan"]["decision"] == "NOT_INDICATED" and x["result_type"] == "fastqc.analysis"' "$analysis"
pass 'FastQC automatically invokes the real Python analyzer and saves JSON/text'

new_case analyzer_skip
project_fixture
write_reads "$MOCK_ROOT/projects/Test project/FastQ/reads.fastq"
export NGSME_ANALYZER_AUTO=1
run_menu $'3\n1\n2\n1\n0\n\n0\n0\n0\n'
contains "$MOCK_ROOT/output" 'Анализ пропущен'
[[ ! -e $MOCK_ROOT/projects/'Test project'/FastQC/Analysis ]] || fail 'skipped analyzer wrote results'
pass 'User can skip interpretation after FastQC'

new_case analyzer_existing_pe
project_fixture
mkdir -p "$MOCK_ROOT/projects/Test project/FastQC"
"$NGSME_TEST_PYTHON" "$PROJECT/tests/fastqc_fixtures.py" "$MOCK_ROOT/projects/Test project/FastQC/left_fastqc.zip" left.fastq
"$NGSME_TEST_PYTHON" "$PROJECT/tests/fastqc_fixtures.py" "$MOCK_ROOT/projects/Test project/FastQC/right_fastqc.zip" right.fastq
run_menu $'3\n1\n5\n1 2\n2\n2\n\n0\n0\n0\n'
contains "$MOCK_ROOT/output" 'Заключений сохранено: 1; ошибок анализатора: 0'
analysis=$(find "$MOCK_ROOT/projects/Test project/FastQC/Analysis" -name 'analysis.json' -print -quit)
"$NGSME_TEST_PYTHON" -c 'import json,sys; x=json.load(open(sys.argv[1],encoding="utf-8")); assert x["context"]["mode"] == "pe"; assert x["extensions"]["ngsme.legacy"]["input_reports"][0]["source_filename"] == "right.fastq"' "$analysis"
[[ ! -f $MOCK_ROOT/ngs-calls.tsv ]] || fail 'ready report analysis reran FastQC'
pass 'Analyze existing ZIPs without FASTQ; R1/R2 assignment is explicitly selected'

test_analyzer_failure

new_case analyzer_missing_python
project_fixture
write_reads "$MOCK_ROOT/projects/Test project/FastQ/reads.fastq"
mkdir -p "$MOCK_ROOT/projects/Test project/FastQC"
printf 'previous immutable report\n' > "$MOCK_ROOT/projects/Test project/FastQC/reads_fastqc.zip"
export NGSME_ANALYZER_AUTO=1 NGSME_ANALYZER_PYTHON="$MOCK_ROOT/missing-python"
run_menu $'3\n1\n2\n1\n1\n\n0\n0\n0\n'
contains "$MOCK_ROOT/output" 'Для истории проекта нужен Python'
[[ -s $MOCK_ROOT/projects/'Test project'/FastQC/reads_fastqc.zip ]] || fail 'missing analyzer Python affected FastQC'
pass 'Missing Python prevents an unlogged operation and preserves prior FastQC results'

fi

for program in fastp trimmomatic; do
    for mode in se pe; do
        new_case "variants_${program}_${mode}"
        trim_fixture
        export NGSME_ANALYZER_AUTO=1
        original=$(cksum "$trim_root/FastQ/sample_R1.fastq")
        tool_choice=1; [[ $program != trimmomatic ]] || tool_choice=2
        if [[ $mode == se ]]; then
            # Each SE report gets its own four variants (eight executions total).
            run_menu $'3\n1\n2\n1\n1\n4\n'"$tool_choice"$'\n\n\n0\n0\n0\n'
            expected=8
        else
            # Explicitly choose the second report as R1 to test binding/order.
            run_menu $'3\n1\n2\n1\n2\n2\n4\n'"$tool_choice"$'\n\n\n0\n0\n0\n'
            expected=4
        fi
        contains "$MOCK_ROOT/output" 'Варианты: успешно 4 из 4; ошибок 0'
        [[ $(ngs_count "$program") == "$expected" ]] || fail 'not all variants ran'
        [[ $(cksum "$trim_root/FastQ/sample_R1.fastq") == "$original" ]] || fail 'variants changed input FASTQ'
        "$NGSME_TEST_PYTHON" - "$trim_root" "$MOCK_ROOT/ngs-calls.tsv" "$program" "$mode" "$expected" <<'PY'
import json, sys
from pathlib import Path
root, calls, tool, mode, count = sys.argv[1:]
root = Path(root)
executions = sorted(root.glob('FastQC/Analysis/run-*/*-variants/*.execution.json'))
assert len(executions) == int(count), executions
qualities = []
for path in executions:
    v = json.loads(path.read_text(encoding='utf-8'))
    e = v['execution']
    assert e['status'] == 'success' and e['optimality_verified'] is False, e
    # Convert Git Bash path to native Windows only inside the test harness.
    def native(s):
        if sys.platform == 'win32' and s.startswith('/') and s[2:3] == '/':
            s = s[1] + ':' + s[2:]
        return Path(s)
    reads, reports = native(e['reads_directory']), native(e['reports_directory'])
    assert reads.is_dir() and reports.is_dir()
    assert len(list(reads.glob('*.fastq.gz'))) == (4 if mode == 'pe' else 1)
    assert json.loads((reads / 'parameters.json').read_text(encoding='utf-8'))['parameters'] == v['parameters']
    qualities.append(v['parameters']['quality_threshold'])
expected_quality = [5, 10, 15, 30 if tool == 'fastp' else 35]
assert qualities == expected_quality * (2 if mode == 'se' else 1), qualities
# Check the real writer, not only the legacy per-variant execution files.
history = [json.loads(line) for line in (root / 'project_history.jsonl').read_text(encoding='utf-8').splitlines()]
assert [e['seq'] for e in history] == list(range(1, len(history)+1))
assert len({e['event_id'] for e in history}) == len(history)
branches = [e for e in history if e['event_type'] == 'branch.created' and e['payload']['kind'] == 'educational']
assert len(branches) == int(count), branches
for event in history:
    if event['event_type'] == 'step.finished' and event['payload']['result']:
        result = event['payload']['result']
        assert result['result_type'] == 'fastqc.analysis'
        copies = [a for a in event['payload']['output_artifacts'] if a['kind'] == 'analysis.json']
        assert len(copies) == 1
        assert json.loads((root / copies[0]['location']['path']).read_text(encoding='utf-8')) == result
assert history[-1]['event_type'] == 'run.finished'
rows = [line.split('\t') for line in Path(calls).read_text(encoding='utf-8').splitlines() if line.startswith(tool+'\t')]
for row in rows:
    if tool == 'fastp':
        source = row[row.index('-i') + 1]
        assert '--disable_adapter_trimming' in row
        q = int(row[row.index('--cut_right_mean_quality')+1])
    else:
        source = row[row.index('-validatePairs')+1] if mode == 'pe' else row[row.index('-summary')+2]
        q = int(next(s for s in row if s.startswith('SLIDINGWINDOW:')).split(':')[2])
    assert '/FastQ/Trimmed/' not in source, source
    assert q in expected_quality
    if mode == 'pe':
        assert source.endswith('sample_R2.fastq'), source
PY
        pass "$program $mode: four distinct independent variants, parameters, execution records and outputs"
    done
done

new_case variant_partial_failure
trim_fixture
export NGSME_ANALYZER_AUTO=1 MOCK_TRIM_FAIL_QUALITY=10
run_menu $'3\n1\n2\n1\n2\n1\n4\n1\n\n\n0\n0\n0\n'
contains "$MOCK_ROOT/output" 'Варианты: успешно 3 из 4; ошибок 1'
[[ $(ngs_count fastp) == 4 ]] || fail 'one failed variant stopped later jobs'
[[ $(find "$trim_root/FastQ/Trimmed" -mindepth 1 -maxdepth 1 -type d ! -name '.*' | wc -l) == 3 ]] || fail 'successful variants missing'
[[ $(find "$trim_root/FastQ/Trimmed" -mindepth 1 -maxdepth 1 -type d -name '.*' | wc -l) == 1 ]] || fail 'failed variant staging not preserved'
grep -rl '"status": "failed"' "$trim_root/FastQC/Analysis" >/dev/null || fail 'failed execution not recorded'
pass 'Failed variant is preserved and recorded while later variants complete'

new_case variants_existing_no_reads
project_fixture
mkdir -p "$MOCK_ROOT/projects/Test project/FastQC"
"$NGSME_TEST_PYTHON" "$PROJECT/tests/fastqc_fixtures.py" "$MOCK_ROOT/projects/Test project/FastQC/ready_fastqc.zip" absent.fastq
run_menu $'3\n1\n5\n1\n1\n4\n1\n\n\n0\n0\n0\n'
contains "$MOCK_ROOT/output" 'Заключений сохранено: 1; ошибок анализатора: 0'
[[ ! -f $MOCK_ROOT/ngs-calls.tsv ]] || fail 'variants ran without source FASTQ'
pass 'Ready ZIP remains analyzable but trimming requires actual matching selected FASTQ'

new_case analyzer_isolated_default
project_fixture
add_analyzer_env
write_reads "$MOCK_ROOT/projects/Test project/FastQ/reads.fastq"
export NGSME_ANALYZER_AUTO=1 NGSME_ANALYZER_PYTHON=
run_menu $'3\n1\n2\n1\n1\n0\n\n\n0\n0\n0\n'
contains "$MOCK_ROOT/output" 'Заключений сохранено: 1; ошибок анализатора: 0'
contains "$MOCK_ROOT/analyzer-calls.tsv" '/envs/ngsme-fastqc-analyzer'
if grep -Fq "$NGSME_HOME/envs/ngsme-fastqc-analyzer/bin/python" "$MOCK_ROOT/calls.tsv"; then
    fail 'analyzer unnecessarily invokes conda run'
fi
pass 'Default analyzer uses its private interpreter directly, without conda run or base imports'

new_case analyzer_pip_failure
export MOCK_PIP_FAIL=1
run_menu
contains "$NGSME_HOME/tools.tsv" $'fastqc-analyzer\tОШИБКА'
contains "$MOCK_ROOT/output" 'Программ с ошибками: 1 из 35'
export MOCK_PIP_FAIL=0
run_menu
contains "$MOCK_ROOT/output" 'все 35 программ доступны'
[[ $(installs) == 1 ]] || fail 'analyzer pip failure was not repaired'
pass 'Analyzer wheel installation failure is recorded and repaired on retry'

new_case analyzer_old_build
add_analyzer_env
printf '#!/usr/bin/env bash\nexit 1\n' > "$NGSME_HOME/envs/ngsme-fastqc-analyzer/bin/python"
run_menu
[[ $(installs) == 1 ]] || fail 'obsolete analyzer build not repaired'
contains "$NGSME_HOME/tools.tsv" $'fastqc-analyzer\tУстановлена'
pass 'Old analyzer build is replaced in the owned environment'

for program in fastp trimmomatic; do
    new_case "confirmed_adapters_$program"
    trim_fixture
    mkdir -p "$trim_root/FastQC"
    export NGSME_ANALYZER_METADATA="$trim_root/metadata.json"
    "$NGSME_TEST_PYTHON" - "$PROJECT/tests" "$trim_root" <<'PY'
import json, sys
from pathlib import Path
sys.path.insert(0, sys.argv[1])
from fastqc_fixtures import write_zip
root = Path(sys.argv[2])
write_zip(root / 'FastQC/known_fastqc.zip', filename='sample_R1.fastq', adapter=15)
(root / 'metadata.json').write_text(json.dumps({'adapters':[{'name':'confirmed','sequence':'ACGTACGTACGT'}]}), encoding='utf-8')
PY
    tool_choice=1; [[ $program != trimmomatic ]] || tool_choice=2
    run_menu $'3\n1\n5\n1\n1\n2\n'"$tool_choice"$'\n\n\n0\n0\n0\n'
    contains "$MOCK_ROOT/output" 'Варианты: успешно 2 из 2; ошибок 0'
    [[ $(ngs_count "$program") == 2 ]] || fail 'known adapter variants did not execute'
    grep -rl 'ACGTACGTACGT' "$trim_root/FastQC/Analysis" --include='*.adapters.fa' >/dev/null || fail 'confirmed adapter FASTA missing'
    if [[ $program == fastp ]]; then
        contains "$MOCK_ROOT/ngs-calls.tsv" --adapter_fasta
    else
        contains "$MOCK_ROOT/ngs-calls.tsv" ILLUMINACLIP:
        export NGSME_ANALYZER_METADATA=
        run_menu $'3\n1\n5\n1\n1\n2\n2\n\n\n0\n0\n0\n'
        contains "$MOCK_ROOT/output" 'Варианты заблокированы'
        [[ $(ngs_count trimmomatic) == 2 ]] || fail 'ILLUMINACLIP ran with unknown adapters'
    fi
    pass "$program adapter variants use exported confirmed sequences; unknown Trimmomatic adapters block execution"
done

new_case grouped_length_pe_variants
trim_fixture
mkdir -p "$trim_root/FastQC"
"$NGSME_TEST_PYTHON" - "$PROJECT/tests" "$trim_root" <<'PY'
from pathlib import Path
import sys
sys.path.insert(0, sys.argv[1])
from fastqc_fixtures import write_zip
root = Path(sys.argv[2])
for side in ('R1', 'R2'):
    write_zip(root / f'FastQC/sample_{side}_fastqc.zip', filename=f'sample_{side}.fastq',
              read_length=151, sequence_length='35-151', length_rows=[['35-39',300],['150-152',700]])
PY
run_menu $'3\n1\n5\n1 2\n2\n1\n4\n1\n\n\n0\n0\n0\n'
contains "$MOCK_ROOT/output" 'План вариантов: ГОТОВ (4)'
contains "$MOCK_ROOT/output" 'Варианты: успешно 4 из 4; ошибок 0'
[[ $(ngs_count fastp) == 4 ]] || fail 'grouped length bounds falsely blocked trimming'
grep -F 'Заключение: NOT_INDICATED; план вариантов: ready' "$trim_root"/logs/*.log >/dev/null || fail 'missing semantic result in log'
pass 'Grouped length bin 150-152 with actual maximum 151 allows PE analysis and four independent variants'

new_case insufficient_data_message
project_fixture
test_root="$MOCK_ROOT/projects/Test project"
mkdir -p "$test_root/FastQC"
"$NGSME_TEST_PYTHON" - "$PROJECT/tests" "$test_root" <<'PY'
from pathlib import Path
import sys
sys.path.insert(0, sys.argv[1])
from fastqc_fixtures import write_zip
write_zip(Path(sys.argv[2]) / 'FastQC/incomplete_fastqc.zip', filename='absent.fastq', missing=['Per base N content'])
PY
run_menu $'3\n1\n5\n1\n1\n4\n1\n\n\n0\n0\n0\n'
contains "$MOCK_ROOT/output" 'План вариантов: ЗАБЛОКИРОВАН'
contains "$MOCK_ROOT/output" 'Варианты: заблокировано планов 1; ошибок выполнения 0'
contains "$MOCK_ROOT/output" 'Заключений сохранено: 1; ошибок анализатора: 0; недостаточно данных: 1'
grep -F 'Per base N content' "$test_root"/logs/*.log >/dev/null || fail 'missing exact blocking reason in log'
[[ ! -f $MOCK_ROOT/ngs-calls.tsv ]] || fail 'incomplete plan executed a trimmer'
! grep -Fq 'Анализ: успешно' "$MOCK_ROOT/output" || fail 'technical success confused with sufficient data'
pass 'Successful partial report exposes the blocked plan and exact missing module before looking for FASTQ'

printf '\nAll %s checks passed. No real packages were installed.\n' "$PASS"
