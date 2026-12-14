#!/bin/sh
set -eu
work=$1
target=$2
d=bb/round5
export INTERIOR_POLY="$work/p.so" QUOTIENT_LIB="$work/q.so" LAST_RESIDUE="$work/r.so" ROUND5_INTERP="$work/interp.so"
sh "$d/build.sh" "$work"
run() { python3 interior/end_checks/limited.py 58 "$@"; }
table() { python3 "$d/export.py" "$1" > "$work/$1"; }
gzip -dc "$d/ia-inverse.txt.gz" > "$work/identity"
case "$target" in
round5)
    table Ia
    "$work/factor" < "$work/identity" > "$work/factors"
    run python3 "$d/orbit.py" "$work"
    run "$work/support" "$work/Ia" "$work/identity" "$work/factors"
    run python3 "$d/small_fibres.py" "$work/identity" "$work/factors"
    run python3 "$d/eigenlines.py" "$work"
    for j in 4 5; do run python3 "$d/sections.py" "$j"; done
    ;;
round5-exact)
    table Ia
    for first in $(seq 0 20 1180); do
        run "$work/exact" "$work/Ia" "$work/identity" "$first" "$((first+20))" > "$work/part-$first"
        cat "$work/part-$first"
    done
    awk '/^exact fibre range/{n+=$7}END{print "[X] distinct accepted fibres",n,"zeros",18*n,"pole bound",20898; if(18*n<=20898)exit 1}' "$work"/part-*
    ;;
round5-residues)
    for state in Ib IIa; do
        table "$state"
        "$work/trace" "$work/$state" 1000003 2 15002 reciprocal > "$work/samples"
        run python3 "$d/other_roots.py" "$state" "$work/$state" "$work/samples"
    done
    python3 "$d/iib_sample.py" 3 5 > "$work/iib"
    python3 - "$work/iib" <<'PY'
from pathlib import Path
import sys,hashlib
raw=Path(sys.argv[1]).read_bytes()
rows=[list(map(int,s.split())) for s in raw.splitlines()]
assert [r[0] for r in rows]==[3,4] and all(len(r)==613 for r in rows)
print('[M] II-beta inverse on two fibres of degree 612 at 1000003, SHA-256',hashlib.sha256(raw).hexdigest())
PY
    ;;
esac
