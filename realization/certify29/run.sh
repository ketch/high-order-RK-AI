#!/bin/sh
# One step of the order-29 certificate (94 stages, word TEt) per call; each step is one single-threaded process.
# usage: sh run.sh REPO WORK STEP      REPO: copy of the repository; WORK: folder for data and logs (ballc.so there)
# Build ballc.so first (FLINT 3, here from the conda environment ~/rk_msolve/env on the workstation):
#   cc -shared -fPIC -O2 REPO/realization/checks/orders20_23_exact/ballc.c $(pkg-config --cflags --libs flint) -o WORK/ballc.so
# The first part is the certified 47-stage predictor of ../certify28 (data/pred28_exact.json there; same first part as 28/89).
# Steps, in order:  open29 (exact opening for the stored zero, checked by exact_opening.py)   t29 (trial: marks of the stored zero
#   taken as exact, no join)   c29 (the certificate: marks as balls from pred28_exact.json, join, tableau)   trees29 (tree and series
#   tests of the tableau)   ctl29 (negative controls)   num29 (numerical builds with fixed opening node orders, compared with the
#   certified tableau and with the stored method erk29_94_a.txt, removed 2026-12-12)   open29s, c29s, trees29s (the same certificate and tests with the
#   opening node order swap = 1 of the stored method erk29_94_a.txt; see realization/cleanup/METHODS.md)
set -e
R=$(cd "$1" && pwd); W=$(cd "$2" && pwd); H=$R/realization/certify29; cd "$W"
BALLC=$W/ballc.so; OMP_NUM_THREADS=1; OPENBLAS_NUM_THREADS=1; MKL_NUM_THREADS=1; PYTHONDONTWRITEBYTECODE=1; export BALLC OMP_NUM_THREADS OPENBLAS_NUM_THREADS MKL_NUM_THREADS PYTHONDONTWRITEBYTECODE
M12=$R/realization/moderate/explicit12; X=$R/realization/checks/orders20_23_exact; PRED=$R/realization/certify28/data/pred28_exact.json
Z=$M12/data/P29E_fit_1.json
py() { log=$1; shift; echo "== $(date) python3 -B $*" > "logs/$log.log"; /usr/bin/time -v python3 -B "$@" >> "logs/$log.log" 2>&1; }
mkdir -p logs
case $3 in
open29) py open29 "$H/make_opening.py" "$R" "$Z" opening29.json
        py exact_opening29 "$X/exact_opening.py" opening29.json ;;
t29)    python3 -B "$H/marks_from_json.py" "$Z" 1e-1200 marks29_trial.json
        py t29 "$H/cert2.py" "$Z" opening29.json marks29_trial.json 2000 out29_trial 1e-90,1e-100 ;;
c29)    CERT_COMPARE=$M12/../../../search/solutions/s94_p29_certify29_c29s.txt; export CERT_COMPARE
        py c29 "$H/cert2.py" "$Z" opening29.json "$PRED" 2000 out29 1e-200,1e-250 ;;
open29s) py open29s "$H/make_opening.py" "$R" "$Z" opening29s.json 1
        py exact_opening29s "$X/exact_opening.py" opening29s.json ;;
c29s)   CERT_COMPARE=$M12/../../../search/solutions/s94_p29_certify29_c29s.txt; export CERT_COMPARE
        py c29s "$H/cert2.py" "$Z" opening29s.json "$PRED" 2000 out29s 1e-200,1e-250 ;;
ctl29)  py ctl29 "$H/cert2.py" "$Z" opening29.json "$PRED" 2000 out29_ctl 1e-200 controls ;;
num29)  K13=$R/realization/moderate/explicit5/data/k13_A1.json; S31=$R/search/solutions/s31_p16_realization_first.txt; CALLER_CWD=$W; export CALLER_CWD
        rm -f num29_wppw0.txt num29_wppw1.txt
        py num29_wppw0 "$H/numbuild.py" "$R" "$Z" "$K13" "$S31" num29_wppw0.txt wppw 0 out29/tableau.txt
        py num29_wppw1 "$H/numbuild.py" "$R" "$Z" "$K13" "$S31" num29_wppw1.txt wppw 1 "$M12/../../../search/solutions/s94_p29_certify29_c29s.txt" ;;
trees29) T=$R/realization/checks/tools
        py forest29 "$T/forest_random.py" out29/tableau.txt 94 29 1 150
        py series29 "$T/series_test_own.py" out29/tableau.txt 94 29 ;;
trees29s) T=$R/realization/checks/tools
        py forest29s "$T/forest_random.py" out29s/tableau.txt 94 29 1 150
        py series29s "$T/series_test_own.py" out29s/tableau.txt 94 29 ;;
*) echo "unknown step $3"; exit 1 ;;
esac
