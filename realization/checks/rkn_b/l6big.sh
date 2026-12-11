# Lemma 6 test, one system, resident-memory cap 32G (virtual cap made msolve fail at ~16G). Args: core i timeout
core=$1; i=$2; T=$3
s=$(date +%s)
systemd-run --user --scope -p MemoryMax=32G -p MemorySwapMax=0 timeout $T taskset -c $core /usr/bin/time -v ~/rk_msolve/inst/bin/msolve -f ms/l6_p7_n6_bhatnz$i.ms -o ms/l6big_bhatnz$i.out > ms/l6big_bhatnz$i.time 2>&1
rc=$?; e=$(date +%s)
echo "RESULT l6big_bhatnz$i rc=$rc time=$((e-s))s maxrss=$(/usr/bin/grep Maximum ms/l6big_bhatnz$i.time | tr -s " ") out=$(head -c 40 ms/l6big_bhatnz$i.out 2>/dev/null | tr "\n" " ")"
