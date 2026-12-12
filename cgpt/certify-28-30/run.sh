#!/bin/sh
set -eu
cd "$(dirname "$0")/../.."
out=cgpt/certify-28-30
lib=realization/checks/orders20_23_exact
git ls-files --error-unmatch "$lib/ballc.c" "$lib/ballc.py" >/dev/null
export BALLC="$(pwd)/$out/ballc.so"
cc -shared -fPIC -O2 "$lib/ballc.c" $(pkg-config --cflags --libs flint) -o "$BALLC"
python3 -B "$out/predict.py" > "$out/predict28.log"
python3 -B "$out/chain.py" 28 > "$out/chain28.log"
RK_TAIL=P29E_fit python3 -B "$out/predict.py" 29 > "$out/predict29.log"
python3 -B "$out/chain.py" 29 > "$out/chain29.log"
RK_TAIL=u30P python3 -B "$out/predict.py" 29 > "$out/predict30.log"
python3 -B "$out/chain.py" 30 > "$out/chain30.log"
rm -f "$BALLC"
