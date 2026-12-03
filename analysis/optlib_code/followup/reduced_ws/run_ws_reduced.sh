#!/bin/bash
# Reduced-parametrization comparison, NonlinearSolve LM (geodesic on) vs MINPACK (rkjit reduced search),
# with the two solvers interleaved start by start on each CPU.
# Usage: ./run_ws_reduced.sh "CPU LIST" s p k0 k1 outdir
#   Start k (k0 <= k < k1) goes to CPU number (k - k0) mod ncpu. On each CPU one Julia worker and one Python
#   worker are started once, pinned to that CPU (taskset) at nice 10, and fed start indices through FIFOs;
#   only one of them computes at a time. For even k the Julia worker runs first, for odd k MINPACK runs
#   first, so changes in machine load affect both solvers equally.
# Environment: JULIA (julia binary), JLENV (Julia project env), PYTHON (python with numpy/scipy/numba/jax),
#   MEMLIMIT_KB (ulimit -v per worker, default 4194304 = 4 GiB),
#   RK_SEARCH (project search/ directory, for rkjit.py, reduced.py, reduced_search*.py).
set -euo pipefail
cd "$(dirname "$0")"
CPUS=($1); S=$2; P=$3; K0=$4; K1=$5; OUT=$6
JULIA=${JULIA:-julia}; JLENV=${JLENV:-../jlenv}; PYTHON=${PYTHON:-python3}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
export XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"
mkdir -p "$OUT"
ncpu=${#CPUS[@]}
for ((c = 0; c < ncpu; c++)); do
  (
    cpu=${CPUS[$c]}
    ulimit -v "${MEMLIMIT_KB:-4194304}"   # address-space cap per worker (default 4 GiB); the 2026-12-03 run got it later via prlimit
    d=$(mktemp -d)
    mkfifo "$d/jin" "$d/jout" "$d/pin" "$d/pout"
    taskset -c "$cpu" nice -n 10 "$JULIA" -t 1 --project="$JLENV" ns_reduced_worker.jl geo "$S" "$P" "$OUT" "cpu$cpu" \
      < "$d/jin" > "$d/jout" 2> "$OUT/cpu${cpu}_julia.stderr" &
    taskset -c "$cpu" nice -n 10 "$PYTHON" minpack_reduced_worker.py "$S" "$P" "$OUT" "cpu$cpu" \
      < "$d/pin" > "$d/pout" 2> "$OUT/cpu${cpu}_python.stderr" &
    exec 3> "$d/jin" 4< "$d/jout" 5> "$d/pin" 6< "$d/pout"
    read -r line <&4; [ "$line" = ready ] || { echo "julia worker on cpu $cpu: $line"; exit 1; }
    read -r line <&6; [ "$line" = ready ] || { echo "python worker on cpu $cpu: $line"; exit 1; }
    check() { [ "$line" = "done $k" ] || { echo "cpu $cpu: unexpected worker reply '$line' for start $k"; exit 1; }; }
    echo "cpu $cpu: workers ready $(date '+%FT%T')"
    for ((k = K0 + c; k < K1; k += ncpu)); do
      if (( k % 2 == 0 )); then
        echo "$k" >&3; read -r line <&4; check; echo "$k" >&5; read -r line <&6; check
      else
        echo "$k" >&5; read -r line <&6; check; echo "$k" >&3; read -r line <&4; check
      fi
      echo "cpu $cpu: start $k done $(date '+%FT%T')"
    done
    echo quit >&3; echo quit >&5
    wait
    rm -rf "$d"
    echo "cpu $cpu: finished $(date '+%FT%T')"
  ) > "$OUT/controller_cpu${CPUS[$c]}.log" 2>&1 &
done
wait
echo "all CPUs finished $(date '+%FT%T')"
