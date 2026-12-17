#!/bin/bash
# launch.sh CORE SECONDS NAME COMMAND...  (workstation, folder rk_dirk18_31; job runs in src/ (src20/ for chain20.jl), log in logs/NAME.log, PID in pids.txt)
core=$1; lim=$2; name=$3; shift 3
# CORE: one of the cores assigned by the supervisor
cd $HOME/rk_dirk18_31 && touch pids.txt
if [ -e logs/$name.log ]; then echo "log exists: $name"; exit 1; fi
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 JULIA_NUM_THREADS=1 JULIA_PROJECT=$HOME/rk_julia/jlenv_ns PATH=$HOME/.juliaup/bin:$PATH
nohup setsid systemd-run --user --scope -q -p MemoryMax=8G -p MemorySwapMax=0 taskset -c $core timeout -k 10 $lim bash -c 'echo "$$ '$name'" >> '$HOME'/rk_dirk18_31/pids.txt; cd '$HOME'/rk_dirk18_31/src && exec "$@"' _ "$@" > $HOME/rk_dirk18_31/logs/$name.log 2>&1 < /dev/null &
