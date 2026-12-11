#!/bin/bash
cd $HOME/rk_o14branches
echo "start $(date -Is)"
/usr/bin/time -v taskset -c 21 $HOME/rk_proofcheck/sing/bin/Singular -q b1_dehom.sing
echo "end $(date -Is) exit $?"
