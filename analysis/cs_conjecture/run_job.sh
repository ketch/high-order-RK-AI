#!/bin/bash
# usage: run_job.sh <name> <args for cs_rigidity.py...>; runs in ~/rk_cs, output out/<name>.log
cd ~/rk_cs
name=$1; shift
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
systemd-run --user --scope -q -p MemoryMax=8G -p MemorySwapMax=0 \
  /usr/bin/time -v taskset -c 32-47 ~/rk_search/venv/bin/python analysis/cs_conjecture/cs_rigidity.py "$@" \
  > out/$name.log 2> out/$name.err
echo "exit $?" >> out/$name.log
