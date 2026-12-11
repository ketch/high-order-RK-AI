#!/bin/sh
# Checker B of realization/certify29: all runs, in the work folder (logs/ there). usage: sh pipeline.sh REPO PY STEP
#   REPO: copy of the repository; PY: python 3 with python-flint 0.9.0 and mpmath (1.3.0 used)
R=$1/realization; PY=$2; Z=$R/moderate/explicit12/data/P29E_fit_1.json; PRED=$R/certify28/data/pred28_exact.json; D=$R/certify29/data
case $3 in
own_s)  $PY -B own29.py $Z $D/opening29s.json $PRED $D/out29s/box.json 2000 1e-200,1e-250 own29s.json ;;
own_0)  $PY -B own29.py $Z $D/opening29.json  $PRED $D/out29/box.json  2000 1e-200,1e-250 own29.json ;;
ctl)    for c in eq:1 eq:150 eq:400 eq:531 eq:540 eq:643 mark:1 mark:2 mark:3 mark:4 mark:5 x0; do
          echo "== control $c"; $PY -B own29.py $Z $D/opening29s.json $PRED $D/out29s/box.json 2000 1e-200 ctl.json control=$c > ctl_last.out 2>&1; st=$?
          grep "Krawczyk\|REJECTED\|PASSED\|Error" ctl_last.out; echo "   exit status $st (3 = rejected, as it should be)"; done ;;
opening) FL=$HOME/rk_msolve/env/lib; cc -shared -fPIC -O2 $R/checks/orders20_23_exact/ballc.c $(PKG_CONFIG_PATH=$FL/pkgconfig pkg-config --cflags --libs flint) -Wl,-rpath,$FL -o ballc.so   # FLINT 3 (conda env on the workstation)
        for sw in 0 1; do python3 -B $R/certify29/make_opening.py $1 $Z my_opening29_$sw.json $sw; done
        cmp my_opening29_0.json $D/opening29.json && echo "opening29.json regenerated: identical"
        cmp my_opening29_1.json $D/opening29s.json && echo "opening29s.json regenerated: identical"
        for f in opening29 opening29s; do echo "== exact_opening.py $f.json"; BALLC=$PWD/ballc.so PYTHONPATH=$R/checks/orders20_23_exact python3 -B $R/checks/orders20_23_exact/exact_opening.py $D/$f.json; done ;;
series) for t in out29s out29; do $PY -B own_series29.py $D/$t/tableau.txt 150 30 1:3,2:4,3:5; done ;;
series_ctl) $PY -B own_series29.py $D/out29s/tableau.txt 150 30 1:3 perturb=a:70:50:1e-100
        $PY -B own_series29.py $D/out29s/tableau.txt 150 30 1:3 perturb=b:60:1e-100
        $PY -B own_series29.py $D/out29s/tableau.txt 150 30 1:3 perturb=a:20:10:1e-120
        $PY -B own_series29.py $D/out29s/tableau.txt 150 30 1:3 perturb=a:94:93:1e-120 ;;
*) echo "unknown step $3"; exit 1 ;;
esac
