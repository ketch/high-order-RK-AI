#!/bin/bash
# launch.sh CORE SECONDS NAME COMMAND...   detached job on one of the cores 8..15, only if the team uses fewer than 32 cores and the core is idle; time limit, memory cap 8 GB, log in logs_ws/NAME.log, PID in pids.txt
core=$1; lim=$2; name=$3; shift 3
case $core in 8|9|10|11|12|13|14|15) ;; *) echo "core not allowed"; exit 1;; esac
out=$(bash "$HOME/rk_sup_dec8/team_cores.sh") || { echo "team_cores.sh failed"; exit 1; }
n=$(echo "$out" | sed -n 's/^team cores in use: \([0-9][0-9]*\) .*/\1/p'); [ -n "$n" ] || { echo "no number from team_cores.sh"; exit 1; }
[ "$n" -lt 32 ] || { echo "team uses $n cores: not started"; exit 1; }
busy=$(ps -eLo psr,pcpu,stat | awk -v c=$core '$1==c && $2>20 && $3 ~ /R/' | wc -l); [ "$busy" -eq 0 ] || { echo "core $core busy"; exit 1; }
cd "$(dirname "$0")/.." && mkdir -p logs_ws && touch pids.txt
if [ -e logs_ws/$name.log ]; then echo "log exists: $name"; exit 1; fi
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 JULIA_NUM_THREADS=1 JULIA_PROJECT=$HOME/rk_julia/jlenv_ns PATH=$HOME/.juliaup/bin:$PATH
nohup setsid systemd-run --user --scope -q -p MemoryMax=8G -p MemorySwapMax=0 taskset -c $core timeout -k 10 $lim bash -c 'echo "$$ '$name'" >> pids.txt; exec "$@"' _ "$@" > logs_ws/$name.log 2>&1 < /dev/null &
