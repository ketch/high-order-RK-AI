#!/bin/sh
# One process at a time. Run "sh check.sh WORK build" from round6 first.
set -eu
cd "$(dirname "$0")"/..
w=$1
export PYTHONPATH=../round5:..:../../interior:../..
export INTERIOR_POLY="$w/p.so" QUOTIENT_LIB="$w/q.so" LAST_RESIDUE="$w/r.so" ROUND5_INTERP="$w/interp.so"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
unset PYTHONOPTIMIZE
case "$2" in
  quick)
    sh iib/build.sh "$w"
    "$w/fast" "$w/iib" 1000003 3 5 2 legacy > "$w/legacy"
    python3 ../round5/iib_sample.py 3 5 --prime 1000003 > "$w/old"
    cmp "$w/legacy" "$w/old"
    echo 'Both 612-sheet rows agree.'
    "$w/fast" "$w/iib" 1009 3 1009 0 search > "$w/places" 2> "$w/search.log"
    cmp "$w/places" iib/places.txt
    python3 iib/lift.py "$w/places"
    python3 iib/control.py
    "$w/fast" "$w/iib" 1009 28 29 0 char > "$w/char-test"
    awk 'NF!=326 || $1!=28 || $2!=0 || $3!=48 || $326!=1 {exit 1} END {if (NR!=1) exit 1}' "$w/char-test"
    python3 iib/charfit.py
    ;;
  measure)
    "$w/fast" "$w/iib" 1000003 3 3133 0 degrees > "$w/measure"
    P=1000003 python3 iib/measure.py "$w/measure"
    ;;
  sample|char)
    lo=$3
    hi=$4
    p=$5
    mode=traces
    if [ "$2" = char ]; then mode=char; fi
    out="$w/$mode-$p-$lo-$hi"
    "$w/fast" "$w/iib" "$p" "$lo" "$hi" 0 "$mode" > "$out.part" 2> "$out.log"
    mv "$out.part" "$out.txt"
    ;;
  charfit)
    p=$3
    python3 -u iib/charfit.py "$w/char-$p.npy" "$w"/char-"$p"-*.txt --prime "$p"
    ;;
  fit)
    p=$3
    python3 -u iib/fit.py "$w/points-$p.json" "$w"/traces-"$p"-*.txt --prime "$p" --fit-only
    ;;
  replay)
    python3 -u iib/fit.py "$w/points-$3.json"
    ;;
  *) echo 'expected quick, measure, sample or char LO HI PRIME, fit or charfit PRIME or replay PRIME' >&2; exit 1 ;;
esac
