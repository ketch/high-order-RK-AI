#!/bin/bash
# checker A, core 2: rerun the replays (lifts) and the searches with the authors' code, in a copy (~/rk_chk_game_a/rerun)
cd ~/rk_chk_game_a
rm -rf rerun && mkdir -p rerun/out && cp gs/*.py rerun/ && cp -r gs/res rerun/res_in && cd rerun
PY=~/rk_gamesearch/venv/bin/python
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
for k in 4 5 6; do echo "== replay s$k"; $PY replay_q.py res_in/s${k}_B20.json 1 20 out/q$k.json; done
for k in 7 8; do echo "== replay s$k (number field)"; $PY replay_q.py res_in/s${k}_B20.json 1 20 out/qnf$k.json; done
for k in 4 5 6 7 8 9 10 11; do echo "== replay r$k (rational mode)"; $PY replay_q.py res_in/r${k}_B20.json 1 20 out/qr$k.json; done
echo "== compare replay outputs with stored"
for f in q4 q5 q6 qnf7 qnf8 qr4 qr5 qr6 qr7 qr8 qr9 qr10 qr11; do $PY -c "
import json,sys
a=json.load(open('out/$f.json')); b=json.load(open('res_in/$f.json'))
same = all(a[x]==b[x] for x in ('k','stages','c','eta','A','orders','verify'))
print('$f', 'identical to stored' if same else 'DIFFERENT from stored', a['stages'], a['verify'])"; done
echo "== rerun searches"
mkdir -p sres
for k in 4 5 6 7 8 9 10; do $PY search.py $k 20 1 1.0 1,2,3 -1 2 1 1 sres/s${k}_B20.json | grep "^k "; done
for k in 11 12; do $PY search.py $k 60 2 1.0 1,2,3 -1 2 1 1 sres/w${k}_B60.json | grep "^k "; done
for k in 14 16 18 20; do GS_MACRO=2,3,4,5 $PY search.py $k 20 1 1.0 1,2,3 -1 2 1 1 sres/mac$k.json | grep "^k "; done
echo "== compare searches with stored"
for f in s4_B20 s5_B20 s6_B20 s7_B20 s8_B20 s9_B20 s10_B20 w11_B60 w12_B60 mac14 mac16 mac18 mac20; do $PY -c "
import json
a=json.load(open('sres/$f.json')); b=json.load(open('res_in/$f.json'))
same = all(a[x]==b[x] for x in ('k','stages','nodes','A','eta','NU','orders','log'))
print('$f', a['stages'], 'identical to stored' if same else 'DIFFERENT from stored (stored %d)' % b['stages'])"; done
echo "== done core2"
