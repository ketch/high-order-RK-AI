#!/bin/bash
# Probe order-11 designs, one design per CPU (manager allocation 32-43, 50-53), nice 10, memory cap.
# Logs: ~/rk_search/p11/probe_<name>.log; writes ~/rk_search/p11/PROBE_DONE at the end.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1 JAX_PLATFORMS=cpu
export XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"
ulimit -v 16000000
cd ~/rk_search/search
CPUS=(32 33 34 35 36 37 38 39 40 41 42 43 50 51 52 53)
i=0
for n in $(../venv/bin/python -c "import designs_hi; print(' '.join(n for n in designs_hi.DESIGNS if '_p11_' in n))" 2>/dev/null); do
  taskset -c ${CPUS[$i]} nice -n 10 ../venv/bin/python -u hi/probe.py $n > ~/rk_search/p11/probe_$n.log 2>&1 &
  i=$((i + 1))
done
wait
echo done > ~/rk_search/p11/PROBE_DONE
