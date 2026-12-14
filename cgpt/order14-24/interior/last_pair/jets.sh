#!/bin/sh
set -eu
scratch=$1
export LOCAL_JETS="$scratch/local-jets.so"
cc -O2 -shared -fPIC $(pkg-config --cflags flint) last_pair/jets.c $(pkg-config --libs flint) -o "$LOCAL_JETS"
for i in $(seq 0 15); do
  python3 end_checks/limited.py 145 python3 -u last_pair/fixed_bases.py "$i" "$scratch/regular-normal"
done
report="$scratch/local-orders.log"
: > "$report"
for k in 0 1 1/2 3/2 5/6 5/3 2 inf; do
  precision_check=0
  if [ "$k" = 1 ]; then precision_check=1; fi
  NORMAL_ORDERS=$precision_check python3 end_checks/limited.py 135 python3 -u last_pair/rational_jets.py "$k" all >> "$report"
done
NORMAL_ORDERS=1 python3 end_checks/limited.py 130 python3 -u last_pair/algebraic_jets.py 1 all >> "$report"
python3 end_checks/limited.py 120 python3 -u last_pair/algebraic_jets.py 5 >> "$report"
cat "$report"
python3 last_pair/jet_total.py "$report"
python3 end_checks/limited.py 145 python3 -u last_pair/reduction_fibres.py "$scratch/local-orders.complete.log" "$scratch/regular-projection" 786433
python3 end_checks/limited.py 120 python3 -u last_pair/layer_cover.py "$scratch/regular-projection" 786433
