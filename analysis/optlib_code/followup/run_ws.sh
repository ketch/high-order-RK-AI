#!/bin/bash
# Run the follow-up comparison on a Linux machine, one single-threaded process per listed CPU (taskset).
# Usage: ./run_ws.sh "CPU LIST" s p nstarts chunk "ARMS" outdir
#   e.g. ./run_ws.sh "8 9 10 11 12 13" 13 9 600 50 "geo nogeo lmpy" out/s13_p9
# Environment:
#   JULIA      path to the julia binary (default: julia)
#   RK_SEARCH  path to the project's search/ directory (needed by lmpy_driver.py: rkjit.py, lm.py)
#   PYTHON     python with numpy, scipy, numba (default: python3)
#   JLENV      Julia project environment (default: ./jlenv; on the workstation ~/rk_julia/jlenv_ns)
# Starts come from data/starts_s{s}_p{p}.txt (generate with gen_starts.py; must have >= nstarts lines).
# Jobs (arm, chunk of starts) are interleaved over arms and dealt round-robin to the CPUs, so all arms
# progress at the same rate; each CPU runs its jobs one after another. Per-job CPU time goes to
# outdir/time_ARM_kK0-K1.txt (/usr/bin/time -p).
# Before the first run, instantiate the Julia environment once:
#   JULIA_DEPOT_PATH=<depot> $JULIA --project=jlenv -e 'using Pkg; Pkg.instantiate(); Pkg.precompile()'
set -euo pipefail
cd "$(dirname "$0")"
CPUS=($1); S=$2; P=$3; N=$4; CH=$5; ARMS=($6); OUT=$7
JULIA=${JULIA:-julia}; PYTHON=${PYTHON:-python3}; JLENV=${JLENV:-jlenv}
mkdir -p "$OUT"
[ "$(wc -l < data/starts_s${S}_p${P}.txt)" -ge "$N" ] || { echo "not enough starts in data/starts_s${S}_p${P}.txt"; exit 1; }
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
jobs=()
for ((k0 = 0; k0 < N; k0 += CH)); do
  k1=$((k0 + CH < N ? k0 + CH : N))
  for a in "${ARMS[@]}"; do jobs+=("$a $k0 $k1"); done
done
ncpu=${#CPUS[@]}
for ((c = 0; c < ncpu; c++)); do
  (
    for ((j = c; j < ${#jobs[@]}; j += ncpu)); do
      read -r a k0 k1 <<< "${jobs[$j]}"
      tf="$OUT/time_${a}_k${k0}-${k1}.txt"
      if [ "$a" = lmpy ]; then
        /usr/bin/time -p -o "$tf" taskset -c "${CPUS[$c]}" "$PYTHON" lmpy_driver.py "$S" "$P" "$k0" "$k1" "$OUT"
      else
        /usr/bin/time -p -o "$tf" taskset -c "${CPUS[$c]}" "$JULIA" -t 1 --project="$JLENV" ns_driver.jl "$a" "$S" "$P" "$k0" "$k1" "$OUT"
      fi
    done
  ) > "$OUT/cpu${CPUS[$c]}.stdout" 2>&1 &
done
wait
echo "all jobs done"
