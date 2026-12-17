#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
py=${PYTHON:-python3}
"$py" -B -c 'import sys,sympy,flint; print("Python",sys.version.split()[0],"SymPy",sympy.__version__,"python-flint",flint.__version__,"FLINT",flint.__FLINT_VERSION__,flush=True)'
for job in middle identity tower guards; do
    "$py" -B ../order14-24/interior/end_checks/limited.py 60 "$py" -Bu "$job.py"
done
