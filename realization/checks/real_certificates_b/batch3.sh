#!/bin/bash
cd ~/rk_chk_real_b
while kill -0 811279 2>/dev/null; do sleep 20; done
for cs in explicit_5_6:150 explicit_5_7:150 explicit_6_7:150 explicit_6_8:150 implicit_5_3:150 implicit_6_4:100 dirk_5_5:100; do
  c=${cs%%:*}; n=${cs##*:}
  timeout 2400 python3 cex_search.py $c $n > logs/cex_$c.log 2>&1
done
for f in cex/*.txt; do
  g=$(basename $f .txt); p=$(echo $g | cut -d_ -f2)
  python3 test_full.py $f $p 100 > logs/cexfull_$g.log 2>&1
done
echo batch3 done
