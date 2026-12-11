#!/bin/sh
# after own30.py (theirs): comparisons, series test, tree test, negative controls; one process at a time
R=../repo/realization; export PYTHONPATH=$HOME/rk_certify28/pylib
python3 -B compare30.py pred28_exact.json own_theirs.json $R/certify30/data/out30/tableau.txt $R/moderate/explicit12/methods/erk30_100_a.txt > logs/compare.log 2>&1
sh series.sh > logs/series.log 2>&1
sh trees.sh > logs/trees.log 2>&1
sh controls30.sh > logs/controls.log 2>&1
