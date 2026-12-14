#!/bin/sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
mkdir -p "$1"
w=$(cd "$1" && pwd)
b=$(cd "$2" && pwd)
cd "$(dirname "$0")"
mode=${3:-small}
export LAST_RESIDUE="$w/r.so"
python3 - "$b" <<'PY'
import sys,hashlib,sympy,numpy
from pathlib import Path
print(sys.version,'sympy',sympy.__version__,'numpy',numpy.__version__)
for n,h in [('curveq','46ae311dc052f89b0499d3aa33aab39afdb5536f01253f70f6f2c28577628643'),('iib','2ccc3c903899df6eda96e8aa7ccb7d7f0b6bd462338f18d0ee7961b7e210b89c')]:
 assert hashlib.sha256((Path(sys.argv[1])/n).read_bytes()).hexdigest()==h
 print(n,h)
PY
pkg-config --modversion flint
small(){
    sh build.sh "$w"
    python3 identities.py "$b/iib"
    python3 geom.py "$b/iib"
    python3 profiles.py "$w" "$b/iib"
    python3 separation.py "$w" "$b/iib"
    python3 lifts.py "$w" "$b/iib"
    python3 main.py "$w" "$b/iib"
    for t in Ib IIa;do
        python3 degree72.py "$t" > "$w/in$t"
        printf '%s ' "$t"
        "$w/d72" < "$w/in$t"
    done
}
arcs(){
    for l in 1 5 6 0;do
        key=cn
        if [ "$l" = 6 ];then key=ct;fi
        m=10
        if [ "$l" = 0 ];then m=32;fi
        "$w/arcs" "$b/iib" "$key.dat" "$l" "$m" > "$w/arc-$l"
        cat "$w/arc-$l"
    done
}
newton(){
    while read -r key m i j;do
        out="$w/out-$key-$i-$j"
        "$w/all" "$b/curveq" "$b/iib" "$key" "$m" "$i" "$j" > "$out"
        grep ' cert \|^done ' "$out"
    done < cases
}
case "$mode" in
  small) small ;;
  arcs) arcs ;;
  newton) newton ;;
  total) python3 count.py "$w" ;;
  all) small; arcs; newton; python3 count.py "$w" ;;
  *) exit 2 ;;
esac
