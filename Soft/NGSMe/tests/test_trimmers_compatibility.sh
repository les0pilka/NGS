#!/usr/bin/env bash
# Real binaries, deliberately synthetic adapter-positive reads. No mocks.
# Usage: bash tests/test_trimmers_compatibility.sh /new/empty/test-directory
set -uo pipefail
SOURCE=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd -P)
destination=${1:?Supply a new test directory}
mkdir -- "$destination" || exit 2
destination=$(cd -- "$destination" && pwd -P)
cp "$SOURCE/ngsme.sh" "$destination/ngsme.sh"
cp -r "$SOURCE/lib" "$destination/lib"
source "$destination/ngsme.sh"
trap cleanup EXIT
CURRENT_PROJECT="$PROJECTS_ROOT/Адаптеры и plain FASTQ"
mkdir -p -- "$CURRENT_PROJECT/FastQ"
pause_screen() { :; }
find_conda || exit 2
PYTHON_BIN="$("$CONDA_BIN" info --base)/bin/python"
"$PYTHON_BIN" - "$CURRENT_PROJECT" <<'PY'
from pathlib import Path
import random
import sys
p = Path(sys.argv[1])
adapter = 'AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC'
(p/'confirmed.fa').write_text('>synthetic_adapter\n' + adapter + '\n')
r = random.Random(45)
for side in (1, 2):
    with (p/f'FastQ/synthetic_R{side}.fastq').open('w') as f:
        for n in range(200):
            seq = ''.join(r.choices('ACGT', k=80)) + adapter
            f.write(f'@test-{n}/{side}\n{seq}\n+\n' + 'I'*len(seq) + '\n')
PY
for mode in SE PE; do
    for tool in trim-galore cutadapt bbduk; do
        TRIM_R1=("$CURRENT_PROJECT/FastQ/synthetic_R1.fastq"); TRIM_R2=()
        [[ $mode != PE ]] || TRIM_R2=("$CURRENT_PROJECT/FastQ/synthetic_R2.fastq")
        start_project_operation "$tool-$mode" || exit 1
        trimmer_info "$tool"
        resolve_project_tool "$TRIM_TOOL_INDEX" || exit 1
        trim_batch "$tool" "$mode" 20 36 4 confirmed provided "$CURRENT_PROJECT/confirmed.fa" || { echo "$MESSAGE"; exit 1; }
        "$PYTHON_BIN" - "$LAST_TRIM_OUTPUT" "$mode" <<'PY'
import gzip
from pathlib import Path
import sys
files = list(Path(sys.argv[1]).glob('*.fastq.gz'))
assert len(files) == (2 if sys.argv[2] == 'PE' else 1)
for path in files:
    with gzip.open(path, 'rt') as f:
        lines = f.read().splitlines()
    assert len(lines) == 800, (path, len(lines))
    assert all(len(s) == 80 for s in lines[1::4]), path
    assert all(len(q) == 80 for q in lines[3::4]), path
PY
        [[ $? == 0 ]] || exit 1
        finish_project_operation
        printf 'PASS: %s %s removes the known adapter; plain input produces valid gzip\n' "$tool" "$mode"
    done
done
printf 'All 6 real adapter/plain-FASTQ checks passed.\n'
