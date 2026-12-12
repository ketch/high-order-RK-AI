#!/bin/sh
# Regenerate the exported order-20 seed (seed20.txt) exactly as run.sh does, but into a kept folder $1 (absolute path).
set -eu
root=$(pwd); work=$1; mkdir -p "$work"
export BALLC="$work/ball.so"
base="$root/cgpt/exact33-34"
cc -shared -fPIC -O2 "$base/matrix.c" $(pkg-config --cflags --libs flint) -o "$BALLC"
d="$root/realization/moderate/explicit20b/data"
python3 -B "$root/realization/checks/orders20_23_exact/joint20.py" "$d/s20_47_e2_1.first.json" "$d/s20_47_e2_1.json" "$work/joint20.pkl" 4000
python3 -B "$base/seed20_prep.py" "$work"
python3 -B "$base/open.py" seed20 "$work/op20.json"
python3 -B "$base/seed20.py" "$work" "$work"
