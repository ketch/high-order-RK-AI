#!/bin/bash
cd ~/rk_chk_gs2_b
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY=~/rk_gamesearch2/venv/bin/python
$PY verify_c.py data/w8.json data/w9.json data/w10.json data/w10_s*.json data/wr10_*.json data/wm*.json
