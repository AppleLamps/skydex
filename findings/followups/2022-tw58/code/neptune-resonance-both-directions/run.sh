#!/usr/bin/env bash
# Linux, Python 3.12. Run in a fresh venv after installing requirements.txt.
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export TW_CACHE="${TW_CACHE:-$(mktemp -d)}"
echo "Keeping integration arrays in $TW_CACHE"
python3 - <<'PY'
from integrate import PREV, hashlib
for line in open('inputs.txt'):
    expected, name = line.split()
    assert hashlib.sha256((PREV/name).read_bytes()).hexdigest()==expected, name
PY
python3 integrate.py
python3 controls.py
python3 fit.py
python3 replay.py
python3 analyze.py
python3 scan.py
