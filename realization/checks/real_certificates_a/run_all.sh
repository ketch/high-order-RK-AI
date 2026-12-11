#!/bin/bash
# run_all.sh: checker A's runs, in ~/rk_chk_real_a on the workstation, one process at a time on core 22
cd ~/rk_chk_real_a
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 count_patterns.py > count_patterns.log 2>&1
python3 sos_own.py > sos_own.log 2>&1
python3 cor4_own.py lin16_s25_4.txt 16 7 > cor4_lin16_s25_4_k7.log 2>&1
python3 cor4_own.py lin16_s25_2.txt 16 7 > cor4_lin16_s25_2_k7.log 2>&1
python3 cor4_own.py lin17_s28_a.txt 17 8 > cor4_lin17_s28_a_k8.log 2>&1
python3 cor4_own.py lin17_s28_b.txt 17 8 > cor4_lin17_s28_b_k8.log 2>&1
python3 cor4_own.py lin16_s25_4.txt 16 3 > cor4_lin16_s25_4_k3.log 2>&1
python3 cor4_own.py lin16_s25_2.txt 16 3 > cor4_lin16_s25_2_k3.log 2>&1
python3 cor4_own.py lin17_s28_a.txt 17 3 > cor4_lin17_s28_a_k3.log 2>&1
python3 cor4_own.py lin17_s28_b.txt 17 3 > cor4_lin17_s28_b_k3.log 2>&1
echo done > run_all.done
