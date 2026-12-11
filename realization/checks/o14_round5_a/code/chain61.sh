#!/bin/bash
# core 61: wait for the support identity (PID 2153974), at most until 3 h after its start, then fibres 1000..1300
cd ~/rk_chk_o14r5_a
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 JULIA_NUM_THREADS=1
J="systemd-run --user --scope -p MemoryMax=32G -p MemorySwapMax=0 taskset -c 61 $HOME/.juliaup/bin/julia --project=env code/fibres.jl"
while kill -0 2153974 2>/dev/null; do
  et=$(ps -o etimes= -p 2153974 | tr -d ' ')
  if [ -n "$et" ] && [ "$et" -gt 10800 ]; then kill 2153974; echo "support stopped at 3 h $(date)"; break; fi
  sleep 30
done
echo "support ended $(date)"
$J data enum 1000 1300 > logs/fib_C.log 2>&1
echo "fib_C ended $(date)"
echo CHAIN61 DONE
