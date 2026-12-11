#!/bin/sh
# Checker B: runs on workstation core 20, from ~/rk_check_endprof_b
PY=~/rk_gamesearch/venv/bin/python
S=src/realization/checks/end_profiles_b
M=src
cd ~/rk_check_endprof_b
for f in realization/moderate/explicit8/methods/erk25_71_a.txt:25:110:1e-35 realization/moderate/explicit8/methods/erk26_76_a.txt:26:110:1e-35 \
  realization/moderate/explicit8/methods/erk27_83_a.txt:27:110:1e-35 realization/moderate/explicit13/methods/erk28_88_a.txt:28:110:1e-35 \
  realization/moderate/explicit32/methods/erk32_118_a.txt:32:140:1e-45 \
  realization/moderate/explicit12/methods/erk29_94_a.txt:29:110:1e-35 realization/moderate/explicit12/methods/erk30_100_a.txt:30:110:1e-35 \
  realization/moderate/explicit13/methods/erk31_107_a.txt:31:140:1e-45; do
  fn=$(echo $f | cut -d: -f1); p=$(echo $f | cut -d: -f2); d=$(echo $f | cut -d: -f3); t=$(echo $f | cut -d: -f4)
  $PY $S/spans_b.py $M/$fn $p $d $t > logs/p$p.log 2>&1
done
echo done > logs/core20.done
