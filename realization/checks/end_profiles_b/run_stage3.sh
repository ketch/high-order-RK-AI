#!/bin/sh
# Checker B: third batch (word residuals; reruns of orders 29-32 with other thresholds), cores 19 and 20
PY=~/rk_gamesearch/venv/bin/python
S=src/realization/checks/end_profiles_b
M=src/realization/moderate
cd ~/rk_check_endprof_b
if [ "$1" = 19 ]; then
  # removed 2026-12-12 (non-record methods; see realization/cleanup/METHODS.md): explicit32/methods/erk32_118_a.txt
  for f in ../../search/solutions/s47_p20_cgpt.txt:20 ../../search/solutions/s94_p29_certify29_c29s.txt:29 ../../search/solutions/s100_p30_certify30.txt:30 \
           ../../search/solutions/s107_p31_exactj31P_94.txt:31 explicit32/methods/erk32_118_a.txt:32 ../../search/solutions/s88_p28_exactb28w_1.txt:28; do
    $PY $S/wordres_b.py $M/${f%:*} ${f#*:} 140 100 > logs/wordres${f#*:}.log 2>&1
  done
  $PY $S/spans_b.py $M/../../search/solutions/s100_p30_certify30.txt 30 110 1e-30 > logs/p30_t30.log 2>&1
  echo done > logs/stage3_19.done
else
  $PY $S/spans_b.py $M/explicit32/methods/erk32_118_a.txt 32 140 1e-40 > logs/p32_t40.log 2>&1  # erk32_118_a.txt removed 2026-12-12; see realization/cleanup/METHODS.md
  $PY $S/spans_b.py $M/../../search/solutions/s107_p31_exactj31P_94.txt 31 140 1e-40 > logs/p31_t40.log 2>&1
  echo done > logs/stage3_20.done
fi
