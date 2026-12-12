#!/bin/bash
ulimit -v 8000000
D=$HOME/rk_cgpt147_a; CORE=${CORE:?set CORE}
/usr/bin/time -f "%e s %M kB" taskset -c $CORE python3 -I $D/adjoint_check.py $D/work/adj.json $D/work/predictor.json 300 1
echo "EXIT $?"
