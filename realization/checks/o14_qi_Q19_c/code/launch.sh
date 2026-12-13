#!/bin/bash
# launch.sh CPU NAME IDX...   (detached, pinned, memory-capped; output in ~/rk_o14_qi_Q19_c/logs/NAME.log)
cpu=$1; name=$2; shift 2
D=~/rk_o14_qi_Q19_c
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export FF_PLACES="0@1009:505,1@1009:506,2@1009:338,3@1009:169,6@1009:2,7@1009:109,8@1009:180,9@1019:700,10@1013:25,11@1013:411,12@1009:696,13@1013:310,14@1009:358,15@1009:451"
nohup setsid bash -c "cd $D && exec systemd-run --user --scope -q -p MemoryMax=16G -p MemorySwapMax=0 taskset -c $cpu $HOME/.juliaup/bin/julia --project=env run.jl regular_polys.txt boundary-bases.json $*" > $D/logs/$name.log 2>&1 < /dev/null &
echo "$! $name" >> $D/pids.txt
