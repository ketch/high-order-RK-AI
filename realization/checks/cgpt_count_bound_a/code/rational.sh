#!/bin/bash
# usage: bash rational.sh MODE PMAX OUTDIR   (run from any directory; OUTDIR must exist)
# Builds the method over Q for p = 3..PMAX (run_rational.py), then checks it with the project's spancheck.py:
# exit 0 expected at order p, exit 1 (first failure) at order p+1.
D=$(cd "$(dirname "$0")" && pwd)
S=$D/../../tools/spancheck/spancheck.py
OUT=$(cd "$3" && pwd)
cd "$D"
for p in $(seq 3 $2); do
  python3 run_rational.py $1 $p "$OUT" || { echo "BUILD FAILED p=$p"; exit 1; }
  f=$(ls "$OUT"/s*_p${p}_$1_rational.txt)
  python3 "$S" "$f" $p; echo "spancheck exit $? (order $p, expect 0)"
  python3 "$S" "$f" $((p+1)); echo "spancheck exit $? (order $((p+1)), expect 1)"
done
echo done
