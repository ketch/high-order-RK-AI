#!/bin/sh
# Checker B: runs on workstation core 20, from ~/rk_check_endprof_b
PY=~/rk_gamesearch/venv/bin/python
S=src/realization/checks/end_profiles_b
M=src
cd ~/rk_check_endprof_b
# removed 2026-12-12 (non-record methods; see realization/cleanup/METHODS.md): realization/moderate/explicit32/methods/erk32_118_a.txt
for f in search/solutions/s71_p25_cgpt.txt:25:110:1e-35 search/solutions/s76_p26_cgpt.txt:26:110:1e-35 \
  search/solutions/s83_p27_cgpt.txt:27:110:1e-35 search/solutions/s88_p28_exactb28w_1.txt:28:110:1e-35 \
  realization/moderate/explicit32/methods/erk32_118_a.txt:32:140:1e-45 \
  search/solutions/s94_p29_certify29_c29s.txt:29:110:1e-35 search/solutions/s100_p30_certify30.txt:30:110:1e-35 \
  search/solutions/s107_p31_exactj31P_94.txt:31:140:1e-45; do
  fn=$(echo $f | cut -d: -f1); p=$(echo $f | cut -d: -f2); d=$(echo $f | cut -d: -f3); t=$(echo $f | cut -d: -f4)
  $PY $S/spans_b.py $M/$fn $p $d $t > logs/p$p.log 2>&1
done
echo done > logs/core20.done
