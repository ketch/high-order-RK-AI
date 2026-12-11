# Theorem 2 tests: linear (word) conditions with n = p-2 stages, modulo two primes; positive controls
G="taskset -c 17 python3 gen_msb.py"
M="taskset -c 17 ~/rk_msolve/inst/bin/msolve"
run() { # name timeout
  s=$(date +%s); timeout $2 $M -f ms/$1.ms -o ms/$1.out; rc=$?; e=$(date +%s)
  echo "RESULT $1 rc=$rc time=$((e-s))s out=$(head -c 40 ms/$1.out 2>/dev/null | tr "\n" " ")"
}
for P in 65521 2147483629; do
  for pn in "4 2" "5 3" "6 4" "7 5"; do set -- $pn
    $G $1 $2 lin $P ms/lin_p$1_n$2_$P.ms; run lin_p$1_n$2_$P 1200
  done
  $G 6 4 lin $P ms/lineta_p6_n4_$P.ms eta; run lineta_p6_n4_$P 1200
  $G 7 5 lin $P ms/lineta_p7_n5_$P.ms eta; run lineta_p7_n5_$P 1200
done
# positive controls (solutions exist): expect no [-1] (finish or time out)
$G 3 2 lin 65521 ms/ctrl_lin_p3_n2.ms; run ctrl_lin_p3_n2 300
$G 4 3 lin 65521 ms/ctrl_lin_p4_n3.ms; run ctrl_lin_p4_n3 300
$G 4 3 full 65521 ms/ctrl_full_p4_n3.ms; run ctrl_full_p4_n3 300
$G 6 5 full 65521 ms/ctrl_full_p6_n5_q12nodes.ms fix:c1=0 fix:c2=32761 fix:c3=16381 fix:c4=49141 fix:c5=1; run ctrl_full_p6_n5_q12nodes 300
# (8, 6): Theorem 2 says empty
$G 8 6 lin 65521 ms/lin_p8_n6_65521.ms; run lin_p8_n6_65521 2400
