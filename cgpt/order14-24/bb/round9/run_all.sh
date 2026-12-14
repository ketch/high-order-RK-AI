#!/bin/sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 BLIS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 P=1000003
unset PYTHONOPTIMIZE
mkdir -p "$1"
w=$(cd "$1" && pwd)
b=$(cd "$2" && pwd)
cd "$(dirname "$0")"
mode=${3:-small}
export ROUND5_INTERP="$w/interp.so" PYTHONPATH=../round5
if [ "$mode" = build ] || [ "$mode" = small ]; then sh build.sh "$w"; fi
case "$mode" in
 build) ;;
 small)
    python3 -c 'import sys, sympy,numpy;print(sys.version,"sympy",sympy.__version__,"numpy",numpy.__version__)'
    pkg-config --modversion flint
    python3 bounds.py
    python3 centres.py
    python3 height.py control
    python3 controls.py "$w"
    python3 - "$b" <<'PY'
import hashlib,sys,pathlib
for f,h in [('curveq','46ae311dc052f89b0499d3aa33aab39afdb5536f01253f70f6f2c28577628643'),('iib','2ccc3c903899df6eda96e8aa7ccb7d7f0b6bd462338f18d0ee7961b7e210b89c')]:
    got=hashlib.sha256((pathlib.Path(sys.argv[1])/f).read_bytes()).hexdigest()
    print(f,got);assert got==h
PY
    "$w/support" "$b/curveq"
    ;;
 pilot)
    for ab in '0 1' '1 0' '1 1' '2 1' '3 2' '5 6' '5 3' '356383 1';do
        set -- $ab
        "$w/stack9" "$b/rows" "$1" "$2" 21
    done
    "$w/det324" time "$b/rows" 1000003 0 250
    ;;
 site)
    # Independent workstation job per (a,b). No concurrent writers per site.
    a=$4;d=$5;n=$6
    root="$w/site-$a-$d"
    "$w/probe" "$b/iib" "$a" "$d" "$n" "$root.raw"
    "$w/recon" "$root.raw" "$n" 41 "$root.tmp"
    ell=$(python3 -c 'import struct,sys;print(struct.unpack("=I",open(sys.argv[1],"rb").read(4))[0])' "$root.raw")
    "$w/fibre" "$b/curveq" "$b/iib" "$a" "$d" "$root.tmp" "$ell" -1
    mv "$root.tmp" "$root.rur"
    ;;
 rows)
    "$w/rows9" "$b/curveq" "$4" "$5" "$w/site-$4-$5.rur" "$6" "$7" "$8" test
    ;;
 norms)
    "$w/mod" "$b/iib" 1000003 "$4" "$5" 0 > "$w/$6"
    ;;
 fit)
    python3 -c 'import sys,numpy as np; a=np.load(sys.argv[1],mmap_mode="r")[-1];print(len(a),*a)' "$4/char-1000003.npy" | "$w/sf" > "$w/poles"
    python3 fit.py "$w" 1 2 3 4 5
    python3 ht.py "$w"
    python3 compare.py "$w" 2f c D T delta X n6 u E3
    ;;
 *) echo 'unknown mode' >&2; exit 2;;
esac

