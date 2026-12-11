# Lemma 6 tests: order-7 (all trees) 6-stage systems with bbar_i != b_i (1 - c_i), modulo 65521.  Args: core, list of i
core=$1; shift
G="taskset -c $core python3 gen_msb.py"
M="taskset -c $core ~/rk_msolve/inst/bin/msolve"
run() { s=$(date +%s); timeout $2 $M -f ms/$1.ms -o ms/$1.out; rc=$?; e=$(date +%s)
  echo "RESULT $1 rc=$rc time=$((e-s))s out=$(head -c 40 ms/$1.out 2>/dev/null | tr "\n" " ")"; }
for i in "$@"; do
  $G 7 6 full 65521 ms/l6_p7_n6_bhatnz$i.ms bhatnz=$i; run l6_p7_n6_bhatnz$i 1800
done
