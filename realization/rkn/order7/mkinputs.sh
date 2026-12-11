#!/bin/bash
# generate msolve inputs (three primes) and Singular inputs (over QQ) for every system in systems.txt; compare the
# 65521 inputs with the author's (~/rk_rkn/ms/), as sets of polynomials up to scalars
cd ~/rk_rkn_o7
for pr in 65521 1073741789 2147483629; do
  /usr/bin/grep -v '^#' systems.txt | while read nm p n o auth; do
    [ -s ms/${nm}_$pr.ms ] || python3 gen7.py $p $n $o ms ms/${nm}_$pr.ms $pr
  done
done
/usr/bin/grep -v '^#' systems.txt | while read nm p n o auth; do
  [ -s sing/${nm}.sing ] || python3 gen7.py $p $n $o sing sing/${nm}.sing
done
/usr/bin/grep -v '^#' systems.txt | while read nm p n o auth; do
  [ "$auth" = "-" ] && continue
  if [ -s ~/rk_rkn/ms/$auth.ms ]; then python3 cmp7.py ms/${nm}_65521.ms ~/rk_rkn/ms/$auth.ms; else echo "$nm: author file $auth.ms missing"; fi
done
