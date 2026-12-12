#!/bin/bash
ulimit -v 8000000
D=$HOME/rk_cgpt147_a; CORE=${CORE:?set CORE}
/usr/bin/time -f "%e s %M kB" taskset -c $CORE python3 -I $D/tableau_check.py $D/repo/search/solutions/s147_p36_reduced_1.txt 147 36 40 147
echo "EXIT $?"
