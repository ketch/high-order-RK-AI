#!/bin/sh
# Checker B: third batch (word residuals; reruns of orders 29-32 with other thresholds), cores 19 and 20
PY=~/rk_gamesearch/venv/bin/python
S=src/realization/checks/end_profiles_b
M=src/realization/moderate
cd ~/rk_check_endprof_b
if [ "$1" = 19 ]; then
  for f in explicit20b/methods/s20_47_a.txt:20 explicit12/methods/erk29_94_a.txt:29 explicit12/methods/erk30_100_a.txt:30 \
           explicit13/methods/erk31_107_a.txt:31 explicit32/methods/erk32_118_a.txt:32 explicit13/methods/erk28_88_a.txt:28; do
    $PY $S/wordres_b.py $M/${f%:*} ${f#*:} 140 100 > logs/wordres${f#*:}.log 2>&1
  done
  $PY $S/spans_b.py $M/explicit12/methods/erk30_100_a.txt 30 110 1e-30 > logs/p30_t30.log 2>&1
  echo done > logs/stage3_19.done
else
  $PY $S/spans_b.py $M/explicit32/methods/erk32_118_a.txt 32 140 1e-40 > logs/p32_t40.log 2>&1
  $PY $S/spans_b.py $M/explicit13/methods/erk31_107_a.txt 31 140 1e-40 > logs/p31_t40.log 2>&1
  echo done > logs/stage3_20.done
fi
