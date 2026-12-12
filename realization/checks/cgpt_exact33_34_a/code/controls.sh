#!/bin/sh
# Negative controls and a positive variation of the Krawczyk tests, plus the project's exact opening check on all six openings.
# Run from the workstation folder (holding repo/, keep/ = kept work folder of run_keep.sh, env.sh).
D=$PWD; R=$D/repo; export BALLC=$D/keep/ball.so PYTHONDONTWRITEBYTECODE=1
python3 -B code/ctl_patch.py $R/cgpt/exact33-34
C=$R/cgpt/exact33-34_ctl
rm -rf $D/ctlwork; cp -a $D/keep $D/ctlwork
one() { echo "=== $*"; env "$@" 2>&1 | /usr/bin/grep -E "CONTROL|Radius|Assertion|Error|residual" ; echo "exit status $?"; }
for v in NONE=1 CTL_EQ=0 CTL_EQ=57 CTL_EQ=111 CTL_CENTER=0 CTL_CENTER=50 CTL_RADIUS=1e-150; do one $v python3 -B $C/predict.py $D/ctlwork k16T1 box; done
for v in NONE=1 CTL_EQ=111; do one $v python3 -B $C/predict.py $D/ctlwork k17T1 box; done
for t in A33t_1 B34a_59; do
  for v in NONE=1 CTL_EQ=0 CTL_EQ=150 CTL_EQ=270 CTL_CENTER=5 CTL_RADIUS=1e-150; do one $v python3 -B $C/correct.py $D/ctlwork $t box; done
done
echo "=== exact_opening.py (realization/checks/orders20_23_exact, unchanged, full program) on the six openings"
for f in $D/keep/*-open.json $D/keep/op20.json; do echo "--- $f"; python3 -B $R/realization/checks/orders20_23_exact/exact_opening.py $f; done
