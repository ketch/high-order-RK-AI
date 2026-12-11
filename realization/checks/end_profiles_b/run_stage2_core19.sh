#!/bin/sh
# Checker B: second batch on workstation core 19 (starts when the first batch on core 19 has finished)
PY=~/rk_gamesearch/venv/bin/python
S=src/realization/checks/end_profiles_b
M=src
cd ~/rk_check_endprof_b
until [ -f logs/core19.done ]; do sleep 20; done
$PY $S/compress_b.py $M/realization/moderate/explicit20b/methods/s20_47_a.txt 100 1e-35 8 > logs/compress20_k8.log 2>&1
$PY $S/compress_b.py $M/realization/moderate/explicit20b/methods/s20_47_a.txt 100 1e-35 9 > logs/compress20_k9.log 2>&1
$PY $S/compress_b.py $M/realization/moderate/explicit9/methods/erk23_60_a.txt 100 1e-35 8 > logs/compress23_k8.log 2>&1
$PY $S/compress_b.py $M/realization/moderate/explicit9/methods/erk23_60_a.txt 100 1e-35 9 > logs/compress23_k9.log 2>&1
echo done > logs/stage2_core19.done
