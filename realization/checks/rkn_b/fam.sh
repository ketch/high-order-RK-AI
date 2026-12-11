set -x
G="taskset -c 18 python3 gen_msb.py 6 5 full 0"
M="timeout 600 taskset -c 18 ~/rk_msolve/inst/bin/msolve"
$G ms/f_c2_13.ms fix:c1=0 fix:c5=1 fix:c2=1/3 rowsum bhat0
$M -f ms/f_c2_13.ms -o ms/f_c2_13.out
$G ms/f_c2_15.ms fix:c1=0 fix:c5=1 fix:c2=1/5 rowsum bhat0
$M -f ms/f_c2_15.ms -o ms/f_c2_15.out
$G ms/f_q13.ms fix:c1=0 fix:c5=1 fix:c2=1/3 fix:c4=2/3 rowsum bhat0
$M -f ms/f_q13.ms -o ms/f_q13.out
$G ms/f_q12_nostruct.ms fix:c1=0 fix:c2=1/2 fix:c3=1/4 fix:c4=3/4 fix:c5=1
$M -f ms/f_q12_nostruct.ms -o ms/f_q12_nostruct.out
$G ms/f_c2_13_c4_45_nostruct.ms fix:c1=0 fix:c5=1 fix:c2=1/3 fix:c4=4/5
$M -f ms/f_c2_13_c4_45_nostruct.ms -o ms/f_c2_13_c4_45_nostruct.out
