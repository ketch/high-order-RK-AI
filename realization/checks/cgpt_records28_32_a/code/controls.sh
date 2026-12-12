#!/bin/sh
# Negative controls and positive variations of the Krawczyk tests (squareness is printed in every run).
# Run in WORK (holding repo/ and keep_rec/ = kept work folder of run_keep.sh). Uses a hard-linked copy ctlrepo/ with patched files.
D=$PWD; export BALLC=$D/keep_rec/ball.so PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1
rm -rf $D/ctlrepo $D/ctlwork; cp -al $D/repo $D/ctlrepo; cp -a $D/keep_rec $D/ctlwork
python3 -B $D/code/ctl_patch.py $D/ctlrepo || exit 1
C=$D/ctlrepo/cgpt
one() { echo "=== $*"; env "$@" 2>&1 | /usr/bin/grep -E "CONTROL|SQUARENESS|Radius|AssertionError|Error" ; }
for p in 28 31; do
  for v in NONE=1 CTL_EQ=0 CTL_EQ=7 CTL_EQ=14 CTL_CENTER=0 CTL_CENTER=14 CTL_PROFILE=3 CTL_PROFILE=12 CTL_RADIUS=1e-180; do
    one $v python3 -B $C/certify-records-28-32/predictor.py $D/ctlwork $p box; done
done
for v in NONE=1 CTL_EQ=0 CTL_EQ=35 CTL_EQ=69 CTL_CENTER=0 CTL_CENTER=40 CTL_RADIUS=1e-170; do
  one $v python3 -B $C/exact33-34/predict.py $D/ctlwork k15_recovered box; done
for t in b28w_1 j31P_94 Z32s_120 Z32s_231; do
  last=270; [ $t = b28w_1 ] && last=209
  for v in NONE=1 CTL_EQ=0 CTL_EQ=150 CTL_EQ=$last CTL_CENTER=5 CTL_RATIO=0 CTL_RATIO=3 CTL_RADIUS=1e-90; do
    one $v python3 -B $C/exact33-34/correct.py $D/ctlwork $t box; done
done
