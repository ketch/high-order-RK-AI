#!/bin/sh
set -eu
w=$1
for spec in 'two 25 8' 'twoX 26 1' 'one 26 8' 'oneX 58 96' 'inf 18 28' 'infX 25 8' 'zero 25 20' 'zeroX 27 56' 'q 17 84'; do
  set -- $spec
  "$w/ea" "$w/curveq" "$w/iib" "$@"
done
python3 origin.py

