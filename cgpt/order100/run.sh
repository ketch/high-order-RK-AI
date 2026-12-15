#!/bin/sh
set -eu
here=$(cd "$(dirname "$0")" && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1
run() { python3 -B "$here/../order14-24/interior/end_checks/limited.py" 59 python3 -B "$@"; }
run "$here/../order50/predictor.py" "$work/seed.json"
run "$here/construct.py" "$work/seed.json" --output "$work/tableau.mod"
python3 - "$work/tableau.mod" <<'PY'
import hashlib,sys
from pathlib import Path
digest=hashlib.sha256(Path(sys.argv[1]).read_bytes()).hexdigest()
assert digest=="fa89378e7e19acf0287711eaab6cc408365843ab68514395ff47aaca23c40640"
print("Verified SHA-256 of the entire finite-field tableau:",digest)
PY
run "$here/audit.py" "$work/tableau.mod"
run "$here/check_decimals.py" "$here/../../search/solutions/s769_p100_rational_1.txt"
