#!/bin/bash
ulimit -v 16777216
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd ~/rk_check_parho_b
python3 - <<"PY"
from rkio import read_tableau
from fractions import Fraction as F
A,b=read_tableau("methods/s32_p12_d12_pipe_exact.txt")
s=len(b)
with open("logs/s32_perturbed.txt","w") as f:
    f.write("# negative control: s32_p12_d12 with b_10 += 1/10^7, b_11 -= 1/10^7\n")
    b[9]+=F(1,10**7); b[10]-=F(1,10**7)
    for i in range(s):
        for j in range(i):
            if A[i][j]: f.write("a %d %d %s\n"%(i+1,j+1,A[i][j]))
    for i in range(s):
        if b[i]: f.write("b %d %s\n"%(i+1,b[i]))
PY
python3 ordercheck.py logs/s32_perturbed.txt 12 crt > logs/crt_negcontrol_s32.log 2>&1
for x in "s23_p10_d11 10" "s30_p12_d14 12" "s32_p12_d12 12" "s37_p13_d13 13" "s41_p14_d14 14" "s51_p15_d15 15" "s57_p16_d16 16" "s65_p17_d17 17"; do
  set -- $x
  /usr/bin/time -v python3 ordercheck.py methods/$1_pipe_exact.txt $2 crt > logs/crt_$1.log 2>&1
done
echo ALLDONE >> logs/crt_s65_p17_d17.log
