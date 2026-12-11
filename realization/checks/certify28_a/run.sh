#!/bin/sh
# Check of the first part of order 28 with 89 stages (CHECK.md). Run on the workstation in a folder WORK that contains
#   repo/   a copy of the needed files of the repository (same relative paths), ballc.so (for predict.py only),
#   pylib/  python-flint 0.9.0 (pip install --target pylib python-flint==0.9.0), and the programs of this folder.
# One single-threaded process per step; every step below took under 70 s and under 250 MB on one core.
set -e
export BALLC=$PWD/ballc.so PYTHONPATH=$PWD/pylib OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
case $1 in
predict)  # ChatGPT's certificate, unchanged: plain rerun (= cgpt/certify-28-30/predict29.log), structure, negative controls
  RK_TAIL=P29E_fit python3 -B run_predict.py repo plain > logs/predict_plain.log 2>&1
  python3 -B run_predict.py repo inspect > logs/predict_inspect.log 2>&1
  python3 -B run_predict.py repo controls > logs/predict_controls.log 2>&1 ;;
seed)     # the earlier checker's enclosure of the order-16 seed (FINDINGS 137), midpoints written with 700 digits
  python3 -B repo/realization/checks/orders16_21_exact/a16.py repo/realization/one_more/order16_31/methods/s31_p16_first.txt a16.pkl 4000
  python3 -B seed700.py repo a16.pkl s31_700.txt > logs/seed700.log 2>&1 ;;
own)      # own formulation, Krawczyk, tableau, comparison with pred28_exact.json; all trees through 14 vertices
  python3 -B own_pred.py s31_700.txt 1e-606 repo/realization/certify28/data/pred_dump.json repo/realization/certify28/data/pred28_exact.json own_pred.json 4000 > logs/own_pred_final.log 2>&1
  python3 -B trees_check.py own_pred.json 2200 14 20 > logs/trees14.log 2>&1
  python3 -B diag_cmp.py own_pred.json repo/realization/certify28/data/pred28_exact.json repo/realization/certify28/data/pred_dump.json > logs/diag_cmp.log 2>&1 ;;
cert)     # realization/certify28/cert2.py, unchanged, with corrected first-part inputs
  sh cert_runs.sh > logs/cert_runs.log 2>&1 ;;
controls) sh ctl.sh > logs/controls.log 2>&1 ;;
esac
