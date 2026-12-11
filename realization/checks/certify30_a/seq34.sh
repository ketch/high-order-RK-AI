#!/bin/sh
# sequential runs on one core (started through launch.sh): main run, cert2's Lemma-D sets, other point; opening rerun checks
R=repo/realization; A="$R/moderate/explicit12/data/u30P_1.json $R/certify30/data/opening30.json $R/certify28/data/pred28_exact.json $R/certify30/data/out30/box.json"
/usr/bin/time -v python3 -B own30.py $A theirs own 1e-150,1e-200 > logs/own_theirs.log 2>&1
/usr/bin/time -v python3 -B own30.py $A theirs cert2 1e-150,1e-200 > logs/own_cert2drop.log 2>&1
/usr/bin/time -v python3 -B own30.py $A round60 own 1e-150,1e-200 > logs/own_round60.log 2>&1
python3 -B $R/certify30/make_opening.py repo $R/moderate/explicit12/data/u30P_1.json opening30_rerun.json > logs/make_opening_rerun.log 2>&1
sha1sum opening30_rerun.json $R/certify30/data/opening30.json >> logs/make_opening_rerun.log
BALLC=$HOME/rk_certify30/work/ballc.so PYTHONPATH=$R/checks/orders20_23_exact:$PYTHONPATH python3 -B $R/checks/orders20_23_exact/exact_opening.py $R/certify30/data/opening30.json > logs/exact_opening_rerun.log 2>&1
