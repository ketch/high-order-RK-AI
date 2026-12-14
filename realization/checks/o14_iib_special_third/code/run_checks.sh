#!/bin/sh
# Reproduce the checks of this folder (A, B, D, F and the cheap arcs).  Run from code/.
# CENTRES: ChatGPT's centres.json (candidate data only).  Logs go to ../logs/.
set -e
C=${CENTRES:-../../../../cgpt/order14-24/bb/round10/centres.json}
L=../logs
python3 test_alg.py                                   >| $L/test_alg.log 2>&1
python3 test_xi.py                                    >| $L/test_xi.log 2>&1
python3 transverse.py $C ed uc ns di ti dz tz         >| $L/A_transverse.log 2>&1
python3 transverse.py $C ns dz --perturb              >| $L/A_transverse_perturbed.log 2>&1
python3 charts.py $C af onef bXf r0f r1f xxf xxi kif kxf kxi >| $L/B_charts.log 2>&1
python3 charts.py $C af kxi --perturb                 >| $L/B_charts_perturbed.log 2>&1
python3 -c "import pure_system as ps; ps.msolve_input(1000003, '../work/pure_A.ms')"
msolve -f ../work/pure_A.ms -o ../work/pure_A.out -P 1 -t 1 > /dev/null 2>&1
python3 pure_verify.py ../work/pure_A.out             >| $L/D_pure_crossings.log 2>&1
python3 pure_verify.py ../work/pure_A.out --perturb   >| $L/D_pure_crossings_perturbed.log 2>&1
python3 f_orders.py                                   >| $L/F_recurrence.log 2>&1
python3 blowup_run.py j A --perturb                   >| $L/F_perturbed.log 2>&1
python3 arcs_run.py s11a 30                           >| $L/C_arc_s11a.log 2>&1
python3 arcs_run.py s11b 30                           >| $L/C_arc_s11b.log 2>&1
python3 arcs_run.py s11a 30 --perturb                 >| $L/C_arc_perturbed.log 2>&1
python3 arcs_run.py l5 19                             >| $L/C_arc_l5.log 2>&1
python3 arcs_run.py l1 19                             >| $L/C_arc_l1.log 2>&1
