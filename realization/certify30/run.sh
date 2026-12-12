#!/bin/sh
# One step of the order-30 certificate (100 stages) per call; each step is one single-threaded process.
# usage: sh run.sh REPO WORK STEP      REPO: copy of the repository; WORK: folder for data and logs (ballc.so there)
# Build ballc.so first (FLINT 3, here from the conda environment ~/rk_msolve/env on the workstation):
#   cc -shared -fPIC -O2 REPO/realization/checks/orders20_23_exact/ballc.c $(pkg-config --cflags --libs flint) -o WORK/ballc.so
# Steps, in order:  seed16 (checker's enclosure of the order-16 seed; needs python-flint on PYTHONPATH)   pred (ChatGPT's predictor
#   certificate rerun and dumped; first part rebuilt; the same 47-stage first part as at order 28 with 89 stages)
#   open30 (exact opening of u30P_1, checked by exact_opening.py)   c30 (order 30, 100 stages)   trees30 (forest_random.py,
#   series_test_own.py on the tableau)   ctl30 (negative controls)   t30 (trial: marks of the stored zero taken as exact numbers)
set -e
R=$(cd "$1" && pwd); W=$(cd "$2" && pwd); H=$R/realization/certify30; cd "$W"
BALLC=$W/ballc.so; OMP_NUM_THREADS=1; OPENBLAS_NUM_THREADS=1; MKL_NUM_THREADS=1; PYTHONDONTWRITEBYTECODE=1; export BALLC OMP_NUM_THREADS OPENBLAS_NUM_THREADS MKL_NUM_THREADS PYTHONDONTWRITEBYTECODE
M12=$R/realization/moderate/explicit12; X=$R/realization/checks/orders20_23_exact
py() { log=$1; shift; echo "== $(date) python3 -B $*" > "logs/$log.log"; /usr/bin/time -v python3 -B "$@" >> "logs/$log.log" 2>&1; }
mkdir -p logs
case $3 in
seed16) C16=$R/realization/checks/orders16_21_exact; S31=$R/search/solutions/s31_p16_realization_first.txt   # needs python-flint (PYTHONPATH)
        py a16 "$C16/a16.py" "$S31" a16.pkl 4000
        py b16 "$C16/b16.py" a16.pkl "$S31" 4000 s31_320.txt ;;
pred)   py pred_dump "$H/cgpt_pred_dump.py" "$R" pred_dump.json
        py pred28_exact "$H/pred28.py" s31_320.txt pred_dump.json pred28_exact.json 2000 exact 1e-318
        sha1sum pred28_exact.json "$R/realization/certify28/data/pred28_exact.json" >> logs/pred28_exact.log ;;
open30) py open30 "$H/make_opening.py" "$R" "$M12/data/u30P_1.json" opening30.json
        py exact_opening30 "$X/exact_opening.py" opening30.json ;;
c30)    CERT_COMPARE=$M12/../../../search/solutions/s100_p30_certify30.txt; export CERT_COMPARE
        py c30 "$H/cert2.py" "$M12/data/u30P_1.json" opening30.json pred28_exact.json 2000 out30 ${BOX30:-1e-150,1e-200} ;;
t30)    python3 -B "$H/marks_from_json.py" "$M12/data/u30P_1.json" 1e-1200 marks30_trial.json
        py t30 "$H/cert2.py" "$M12/data/u30P_1.json" opening30.json marks30_trial.json 2000 out30_trial ${BOX30:-1e-150,1e-200} ;;
ctl30)  py ctl30 "$H/cert2.py" "$M12/data/u30P_1.json" opening30.json pred28_exact.json 2000 out30_ctl ${BOX30:-1e-150} controls ;;
trees30) T=$R/realization/checks/tools
        py forest30 "$T/forest_random.py" out30/tableau.txt 100 30 1 150
        py series30 "$T/series_test_own.py" out30/tableau.txt 100 30 ;;
*) echo "unknown step $3"; exit 1 ;;
esac
