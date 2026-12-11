#!/bin/sh
# Checker B: runs on workstation core 19, from ~/rk_check_endprof_b (src/ = copy of the repository files)
PY=~/rk_gamesearch/venv/bin/python
S=src/realization/checks/end_profiles_b
M=src
cd ~/rk_check_endprof_b
$PY $S/game_verify_b.py $M/realization/moderate/explicit20b/methods/s20_47_a.txt 100 1e-35 8 9 > logs/game20.log 2>&1
$PY $S/cert_b.py $M/realization/moderate/explicit20b/methods/s20_47_a.txt 1e-78 1e-35 finish:8 finish:9 start:11 start:10 start:8 > logs/cert20.log 2>&1
$PY $S/spans_b.py $M/realization/checks/orders20_23_exact/tmp/s47_310.txt 20 340 1e-100 > logs/p20_310.log 2>&1
$PY $S/cert_b.py $M/realization/moderate/explicit9/methods/erk23_60_a.txt 1e-78 1e-35 finish:8 finish:9 start:14 start:13 > logs/cert23.log 2>&1
$PY $S/spans_b.py $M/search/solutions/s13_p9_hpproj_khashin_j1.txt 9 100 1e-35 > logs/p9.log 2>&1
$PY $S/spans_b.py $M/search/solutions/s17_p11_zhang_rkresearch.txt 11 60 1e-20 > logs/p11.log 2>&1
for f in search/solutions/s19_p12_realization_first.txt:12 search/solutions/s22_p13_realization_first.txt:13 \
  search/solutions/s25_p14_realization_small.txt:14 realization/one_more/order15/methods/s28_p15_first.txt:15 \
  realization/moderate/explicit5/data/s31_p16_first.txt:16 realization/one_more/order17c/methods/s35_p17_first.txt:17 \
  realization/moderate/explicit18two/methods/s39_p18_first.txt:18 realization/moderate/explicit19two/methods/s43_p19_first.txt:19 \
  realization/moderate/explicit20b/methods/s20_47_a.txt:20 realization/moderate/explicit20to22/methods/s21_52_a.txt:21 \
  realization/moderate/explicit20to22/methods/s22_56_a.txt:22 realization/moderate/explicit9/methods/erk23_60_a.txt:23 \
  realization/moderate/explicit7/methods/erk24_65_a.txt:24; do
  fn=${f%:*}; p=${f#*:}
  $PY $S/spans_b.py $M/$fn $p 110 1e-35 > logs/p$p.log 2>&1
done
echo done > logs/core19.done
