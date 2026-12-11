#!/bin/bash
cd ~/rk_chk_gs2_b
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
~/rk_gamesearch2/venv/bin/python controls_c.py data/s7_B20.json data/s8_B20.json data/wm13.json
