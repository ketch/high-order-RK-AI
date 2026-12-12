#!/bin/sh
# One step of the order-28 certificate per call; each step is one single-threaded process.
# usage: sh run.sh REPO WORK STEP      REPO: copy of the repository; WORK: folder for data and logs (ballc.so there)
# Build ballc.so first (FLINT 3, here from the conda environment ~/rk_msolve/env on the workstation):
#   cc -shared -fPIC -O2 REPO/realization/checks/orders20_23_exact/ballc.c $(pkg-config --cflags --libs flint) -o WORK/ballc.so
# Steps, in order:  seed16 (checker's enclosure of the order-16 seed; needs python-flint on PYTHONPATH)   pred (ChatGPT's predictor
#   certificate rerun and dumped; our first part rebuilt)   open28 (exact opening, checked by exact_opening.py)   c28 (order 28, 89 stages)
#   trees28 (forest_random.py, series_test_own.py on the tableau)   ctl28 (negative controls)   open26, c26 (control: order 26)   t28, t88 (trials)
set -e
R=$(cd "$1" && pwd); W=$(cd "$2" && pwd); H=$R/realization/certify28; cd "$W"
BALLC=$W/ballc.so; OMP_NUM_THREADS=1; OPENBLAS_NUM_THREADS=1; MKL_NUM_THREADS=1; PYTHONDONTWRITEBYTECODE=1; export BALLC OMP_NUM_THREADS OPENBLAS_NUM_THREADS MKL_NUM_THREADS PYTHONDONTWRITEBYTECODE
M8=$R/realization/moderate/explicit8; X=$R/realization/checks/orders20_23_exact
py() { log=$1; shift; echo "== $(date) python3 -B $*" > "logs/$log.log"; /usr/bin/time -v python3 -B "$@" >> "logs/$log.log" 2>&1; }
mkdir -p logs
case $3 in
seed16) C16=$R/realization/checks/orders16_21_exact; S31=$R/search/solutions/s31_p16_realization_first.txt   # needs python-flint (PYTHONPATH)
        py a16 "$C16/a16.py" "$S31" a16.pkl 4000
        py b16 "$C16/b16.py" a16.pkl "$S31" 4000 s31_320.txt ;;
pred)   py pred_dump "$H/cgpt_pred_dump.py" "$R" pred_dump.json
        py pred28_exact "$H/pred28.py" s31_320.txt pred_dump.json pred28_exact.json 2000 exact 1e-318 ;;
open26) py open26 "$H/make_opening.py" "$R" "$M8/data/t26c_1.json" opening26.json
        py exact_opening26 "$X/exact_opening.py" opening26.json
        python3 -B -c "import json,sys; a=json.load(open('opening26.json')); b=json.load(open(sys.argv[1])); print('same opening as ChatGPT opening26.json:', a==b)" "$R/cgpt/certify-26-27/opening26.json" >> logs/open26.log ;;
open28) py open28 "$H/make_opening.py" "$R" "$M8/data/t28b_1.json" opening28.json
        py exact_opening28 "$X/exact_opening.py" opening28.json ;;
c26)    python3 -B "$H/marks_from_json.py" "$M8/data/t26c_1.json" 1e-120 marks26.json
        py c26 "$H/cert2.py" "$M8/data/t26c_1.json" opening26.json marks26.json 2000 out26 1e-70,1e-75 ;;
c28)    CERT_COMPARE=$M8/methods/erk28_89_a.txt; export CERT_COMPARE  # erk28_89_a.txt removed 2026-12-12; see realization/cleanup/METHODS.md
        py c28 "$H/cert2.py" "$M8/data/t28b_1.json" opening28.json pred28_exact.json 2000 out28 1e-200,1e-250 ;;
t28)    python3 -B "$H/marks_from_json.py" "$M8/data/t28b_1.json" 1e-1200 marks28_trial.json
        py t28 "$H/cert2.py" "$M8/data/t28b_1.json" opening28.json marks28_trial.json 2000 out28_trial 1e-90,1e-100 ;;
t88)    M13=$R/realization/moderate/explicit13/data
        py open88 "$H/make_opening.py" "$R" "$M13/b28w_1.json" opening88.json
        py exact_opening88 "$X/exact_opening.py" opening88.json
        python3 -B "$H/marks_from_json.py" "$M13/b28w_1.json" 1e-1200 marks88_trial.json
        py t88 "$H/cert2.py" "$M13/b28w_1.json" opening88.json marks88_trial.json 2000 out88_trial 1e-90,1e-100 ;;
ctl28)  py ctl28 "$H/cert2.py" "$M8/data/t28b_1.json" opening28.json pred28_exact.json 2000 out28_ctl 1e-200 controls ;;
trees28) T=$R/realization/checks/tools
        py forest28 "$T/forest_random.py" out28/tableau.txt 89 28 1 150
        py series28 "$T/series_test_own.py" out28/tableau.txt 89 28 ;;
*) echo "unknown step $3"; exit 1 ;;
esac
