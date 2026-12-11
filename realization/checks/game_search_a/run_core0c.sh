#!/bin/bash
# checker A, core 0, third part: is the current search code deterministic? (k = 8 twice), and test_opening.py
cd ~/rk_chk_game_a/rerun
PY=~/rk_gamesearch/venv/bin/python
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
for r in 1 2; do $PY search.py 8 20 1 1.0 1,2,3 -1 2 1 1 sres/s8_again$r.json | grep "^k "; done
$PY -c "
import json
a=json.load(open('sres/s8_again1.json')); b=json.load(open('sres/s8_again2.json'))
print('two runs of the current code at k = 8 identical:', all(a[x]==b[x] for x in ('nodes','A','eta','NU','log')), a['stages'], b['stages'])"
echo "== test_opening.py"; $PY test_opening.py
echo "== done core0c"
