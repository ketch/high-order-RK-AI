#!/bin/bash
# all modular profile / W runs; logs in logs/mod_p{p}_{kind}_P{prime}.log
cd "$(dirname "$0")"
for P in 2147483647 998244353; do
  for p in 5 6 7 8 9 10; do
    for kind in generic S1; do
      python3 profiles_mod.py $p $kind 2 $((p+1)) $P >| logs/mod_p${p}_${kind}_P${P}.log
    done
  done
  for p in 5 6 7 8 9; do
    for kind in S2 S3 S4 S5 S6 zero; do
      python3 profiles_mod.py $p $kind 2 $((p+3)) $P >| logs/mod_p${p}_${kind}_P${P}.log
    done
  done
done
