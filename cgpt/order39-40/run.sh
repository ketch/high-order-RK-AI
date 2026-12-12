#!/bin/sh
set -eu
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
export BALLC="$work/ball.so" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONUNBUFFERED=1 PYTHONDONTWRITEBYTECODE=1
run() { python3 -B "$root/cgpt/order14-24/interior/end_checks/limited.py" 58 python3 -B "$@"; }
base="$root/cgpt/exact33-34"
cc -shared -fPIC -O2 "$base/matrix.c" $(pkg-config --cflags --libs flint) -o "$BALLC"
d="$root/realization/moderate/explicit20b/data"
run "$root/realization/checks/orders20_23_exact/joint20.py" "$d/s20_47_e2_1.first.json" "$d/s20_47_e2_1.json" "$work/joint20.pkl" 4000
run "$base/seed20_prep.py" "$work"
run "$base/open.py" seed20 "$work/op20.json"
run "$base/seed20.py" "$work" "$work"
run "$here/seed.py" "$work"
if [ "$#" -eq 0 ]; then set -- 39 40; fi
for p do
    case "$p" in
        39) s=172;;
        40) s=180;;
        *) echo "Unknown order $p" >&2; exit 2;;
    esac
    run "$here/build.py" "$work" "$p"
    file="$root/search/solutions/s${s}_p${p}_exact_1.txt"
    cmp "$work/s${s}_p${p}.txt" "$file"
    echo "Verified every byte of $(basename "$file")"
    run "$here/audit.py" "$p" "$file"
done
