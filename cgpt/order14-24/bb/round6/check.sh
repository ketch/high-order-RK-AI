#!/bin/sh
# Run with a fresh, dedicated scratch directory. Do not compile with NDEBUG.
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
work=$1
mkdir -p "$work"
w=$(cd "$work" && pwd)
cd "$(dirname "$0")"
export PYTHONPATH=../round5:..:../../interior:../..
export INTERIOR_POLY="$w/p.so" QUOTIENT_LIB="$w/q.so" LAST_RESIDUE="$w/r.so" ROUND5_INTERP="$w/interp.so"
case "${2:-all}" in
 build|all)
  (cd ../.. && sh bb/round5/build.sh "$w")
  for f in discriminant split validate; do
    c++ -O3 -std=c++17 $(pkg-config --cflags flint) "$f.cpp" $(pkg-config --libs flint) -o "$w/$f"
  done
  for s in Ib IIa; do python3 ../round5/export.py "$s" > "$w/$s"; done
  ;;
esac
python3 degrees.py
for s in Ib IIa; do
  case "${2:-all}" in
   critical|all)
    "$w/discriminant" "$w/$s" "$w/$s.res" 0 1000
    "$w/discriminant" "$w/$s" "$w/$s.res" -1 "$w/$s.disc"
    "$w/validate" "$w/$s" "$w/$s.disc"
    "$w/split" "$w/$s.disc" < "$s.known" > "$w/$s.split"
    python3 -u critical.py "$s" "$w"
    python3 -u orbits.py "$w/$s.split"
    ;;
  esac
  case "${2:-all}" in
   main|all)
    if [ "$s" = Ib ]; then primes="1000003 1000033 1000039 1000099"; else primes="1000003 1000033 1000037 1000039 1000081"; fi
    python3 -u modular.py "$s" "$w" $primes
    python3 -u fibre.py "$s"
    ;;
  esac
done
