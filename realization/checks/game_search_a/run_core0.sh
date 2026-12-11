#!/bin/bash
# checker A, core 0: independent checks of the stored results (run in ~/rk_chk_game_a)
cd ~/rk_chk_game_a
PY=~/rk_gamesearch/venv/bin/python
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
R=gs/res
echo "== cubic fields"; $PY chk_cubic.py $R/qnf7.json $R/qnf8.json
echo "== negative controls"; $PY negctl.py
echo "== lem:opening"; $PY chk_opening.py $R/s4_B20.json $R/s5_B20.json $R/s6_B20.json $R/r4_B20.json $R/r5_B20.json $R/r6_B20.json
echo "== env.verify rerun"; $PY rerun_verify.py gs $R/s*_B20.json $R/r*_B20.json $R/w*_B60.json $R/mac*.json $R/seed*.json
echo "== mod P, own closure"; $PY chk_modp.py $R/s4_B20.json $R/s5_B20.json $R/s6_B20.json $R/s7_B20.json $R/s8_B20.json $R/s9_B20.json $R/s10_B20.json $R/w11_B60.json $R/w12_B60.json $R/mac14.json $R/mac16.json $R/mac18.json $R/mac20.json
echo "== mod P, other stored systems"; $PY chk_modp.py $R/r4_B20.json $R/r5_B20.json $R/r6_B20.json $R/r7_B20.json $R/r8_B20.json $R/r9_B20.json $R/r10_B20.json $R/r11_B20.json $R/r12_B20.json $R/s11_B20.json $R/s12_B20.json $R/s14_B20.json $R/s16_B20.json $R/s18_B20.json $R/s20_B20.json $R/s24_B20.json $R/w13_B60.json $R/w14_B60.json $R/mac12.json $R/seed12.json $R/seed20.json
echo "== exact, over Q and the cubic fields"; $PY chk_exact.py $R/q4.json $R/q5.json $R/q6.json $R/qnf7.json $R/qnf8.json $R/qr4.json $R/qr5.json $R/qr6.json $R/qr7.json $R/qr8.json $R/qr9.json $R/qr11.json $R/qr10.json
echo "== done core0"
