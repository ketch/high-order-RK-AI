#!/bin/sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 BLIS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
mkdir -p "$1"
w=$(cd "$1" && pwd)
cd "$(dirname "$0")"
mode=${2:-all}
case "$mode" in
  build|all)
    (cd ../.. && sh bb/round5/build.sh "$w")
    sh ../round6/iib/build.sh "$w"
    sh build.sh "$w"
    python3 -c 'import sympy, numpy, sys;print(sys.version, "sympy", sympy.__version__, "numpy", numpy.__version__)'
    pkg-config --modversion flint
    ;;
esac
case "$mode" in
  curve|all)
    python3 bound.py "$w/iib"
    "$w/crt8" "$w/iib" 85 "$w/crt-part"
    "$w/crt8" "$w/iib" 75 "$w/curveq" 85 "$w/crt-part"
    ;;
esac
case "$mode" in
  check|all)
    python3 -c 'import sys,hashlib;h=hashlib.sha256(open(sys.argv[1],"rb").read()).hexdigest();print("curve sha256",h);assert h=="46ae311dc052f89b0499d3aa33aab39afdb5536f01253f70f6f2c28577628643"' "$w/curveq"
    sh checks.sh "$w"
    "$w/lift8" control
    ;;
  pencil)
    "$w/pencil2" "$w/iib" 1000003 0 112 "$w/rows"
    "$w/pencil3" "$w/iib" 1000003 0 163 -
    ;;
  content)
    p=${4:-1000003}
    r="$w/rows"
    if [ "$p" != 1000003 ];then r="$w/rows-$p";fi
    python3 -c 'import sys,numpy as np;a=np.load(sys.argv[1]);assert a.shape==(325,14758);a[-1].astype("uint64").tofile(sys.argv[2])' "$3/char-$p.npy" "$w/top-$p"
    "$w/detprobe" "$r" "$w/top-$p"
    ;;
  prime)
    "$w/pencil2" "$w/iib" "$3" 0 112 "$w/rows-$3"
    test -s "$w/rows-$3"
    ;;
  height|packed)
    p=$3
    tmp=$(mktemp "$w/temporary-$p.XXXXXX")
    trap 'rm -f "$tmp"' EXIT
    "$w/pencil2" "$w/iib" "$p" 0 112 "$tmp"
    if [ "$mode" = packed ];then
      "$w/lift8" pack "$tmp" "$w/residue-$p.part"
      mv "$w/residue-$p.part" "$w/residue-$p"
    else
      python3 height.py compact "$tmp" > "$w/probe-$p"
    fi
    ;;
  build|curve) ;;
  *) echo 'Use build, curve, check, pencil, content, prime, packed, or height' >&2; exit 1;;
esac
