# side test: is bbar = b(1-c) forced also for 5-stage order-6 methods?  and correct q12-node positive control
G="taskset -c 18 python3 gen_msb.py"
M="taskset -c 18 ~/rk_msolve/inst/bin/msolve"
run() { s=$(date +%s); timeout $2 $M -f ms/$1.ms -o ms/$1.out; rc=$?; e=$(date +%s)
  echo "RESULT $1 rc=$rc time=$((e-s))s out=$(head -c 40 ms/$1.out 2>/dev/null | tr "\n" " ")"; }
$G 6 5 full 65521 ms/ctrl_q12nodes_ok.ms fix:c1=0 fix:c2=1/2 fix:c3=1/4 fix:c4=3/4 fix:c5=1; run ctrl_q12nodes_ok 300
for i in 1 2 3 4 5; do $G 6 5 full 65521 ms/side_p6_n5_bhatnz$i.ms bhatnz=$i; run side_p6_n5_bhatnz$i 600; done
