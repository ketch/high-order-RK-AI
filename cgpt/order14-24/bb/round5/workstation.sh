#!/bin/sh
# Place independent shards in the same work directory. Defaults use one thread.
set -eu
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
if [ "$(uname -s)" = Linux ]; then ulimit -v 31457280; fi
action=$1
mkdir -p "$2"
work=$(cd "$2" && pwd)
cd "$(dirname "$0")/../.."
shift 2
d=bb/round5
export INTERIOR_POLY="$work/p.so" QUOTIENT_LIB="$work/q.so" LAST_RESIDUE="$work/r.so" ROUND5_INTERP="$work/interp.so"
case "$action" in
    prepare)
        sh "$d/build.sh" "$work"
        for state in Ia Ib IIa; do
            python3 "$d/export.py" "$state" > "$work/$state.new"
            mv "$work/$state.new" "$work/$state"
        done
        ;;
    primes)
        state=$1
        python3 "$d/reconstruct.py" "$work" "$work/$state.identity.gz" --state "$state" --cache "$work/cache" --prime-range "$2" "$3"
        ;;
    crt)
        state=$1
        python3 "$d/reconstruct.py" "$work" "$work/$state.identity.gz" --state "$state" --cache "$work/cache" --limit "${2:-2000}"
        gzip -dc "$work/$state.identity.gz" > "$work/$state.identity.new"
        mv "$work/$state.identity.new" "$work/$state.identity"
        ;;
    verify)
        state=$1
        "$work/exact" "$work/$state" "$work/$state.identity" "$2" "$3"
        ;;
    pilot)
        "$work/exact" "$work/$1" pilot "$2" "$3"
        ;;
    residues)
        state=$1
        "$work/trace" "$work/$state" 1000003 2 15002 reciprocal > "$work/$state.samples"
        python3 "$d/other_roots.py" "$state" "$work/$state" "$work/$state.samples"
        ;;
    iib-lines)
        python3 "$d/iib_sample.py" "$1" "$2" --prime "${3:-1000003}"
        ;;
    iib-fit)
        python3 "$d/line_fit.py" "$@"
        ;;
    section)
        python3 "$d/sections.py" "$1"
        ;;
    input)
        python3 "$d/pair_input.py" "$@"
        ;;
    pair)
        python3 "$d/run_pair.py" "$work" "$@"
        ;;
    *) echo 'use prepare, primes, crt, verify, pilot, residues, iib-lines, iib-fit, section, input or pair' >&2; exit 2 ;;
esac
