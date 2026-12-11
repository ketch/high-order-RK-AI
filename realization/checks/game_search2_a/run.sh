#!/bin/bash
# Checker A of game_search2: all runs, one after the other (about 10 minutes on one core).
# Needs python3 with python-flint 0.9, sympy and numba (the venv of ../../game_search works).
# usage (from a scratch folder W containing copies of: this folder's *.py; regen/ with
#   ../../game_search2/{lift.py,qe.py}, ../../game_search/{nf.py,env_q.py}, regen/opening/op20.json
#   (= ../orders20_23_exact dump.py output, md5 91e35aa70725b70f3d44bf05d73408ba), regen/res/ with
#   ../../game_search2/res/{w8,w9,w10_s3_B20,wm11_B60,wm12_B60,wm11,wm12}.json; p2/ with
#   ../../game_search/{env.py,linalg.py} and ../../game_search2/transfer.py):  sh run.sh PYTHON
set -e
PY=$1; mkdir -p logs
# 1. regenerate the lifts (author's lift.py, seed 1, 20 tries)
(cd regen && $PY lift.py opening/op20.json res/w8.json 1 20 lift8.json > ../logs/regen_lift8.log 2>&1)
(cd regen && $PY lift.py opening/op20.json res/w9.json 1 20 lift9.json > ../logs/regen_lift9.log 2>&1)
(cd regen && $PY lift.py opening/op20.json res/w10_s3_B20.json 1 20 lift10_s3.json > ../logs/regen_lift10.log 2>&1)
# 2. own exact verification of the lifts, and negative controls
for k in 8 9; do $PY -u chk_lift.py regen/lift$k.json > logs/chk${k}_regen.log 2>&1; $PY -u ctrl.py regen/lift$k.json > logs/ctrl$k.log 2>&1; done
$PY -u chk_lift.py regen/lift10_s3.json > logs/chk10_regen.log 2>&1
timeout 600 $PY -u ctrl.py regen/lift10_s3.json > logs/ctrl10.log 2>&1 || true   # its last control does not finish
# 3. the opening, exactly and modulo P
$PY -u chk_opening.py regen/opening/op20.json 10 > logs/chk_opening.log 2>&1
# 4. stored modular plays modulo P, and replays modulo other primes
$PY -u chk_mod.py regen/opening/op20.json regen/res/wm11_B60.json regen/res/wm12_B60.json regen/res/wm11.json regen/res/wm12.json > logs/chk_mod.log 2>&1
sed -i "s/2147483579/2147482873/g" p2/env.py p2/linalg.py p2/transfer.py
for q in 2147482697 2147482693 2147482681 2147482663 2147482621 2147482591 2147482343 2147482327; do
  mkdir -p p2_$q; cp p2/env.py p2/linalg.py p2/transfer.py replay_p2.py p2_$q/
  sed -i "s/2147482873/$q/g" p2_$q/env.py p2_$q/linalg.py p2_$q/transfer.py
  for w in wm11_B60 wm12_B60; do (cd p2_$q && $PY -u replay_p2.py ../regen/res/$w.json 1 30 > ../logs/p2_${w}_$q.log 2>&1 || true); done
done
