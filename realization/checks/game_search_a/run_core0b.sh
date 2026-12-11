#!/bin/bash
# checker A, core 0, second part: env.verify rerun (fixed) and the large rational systems
cd ~/rk_chk_game_a
PY=~/rk_gamesearch/venv/bin/python
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
R=gs/res

echo "== exact (plain-rational parser) on all lifted systems"; $PY chk_exact.py $R/q4.json $R/q5.json $R/q6.json $R/qnf7.json $R/qnf8.json $R/qr4.json $R/qr5.json $R/qr6.json $R/qr7.json $R/qr8.json $R/qr9.json $R/qr11.json $R/qr10.json
echo "== done core0b"
