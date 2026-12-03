#!/bin/bash
# Free searches (task 2) with ns_driver.jl (NonlinearSolve LM, geodesic acceleration), copied to ~/rk_cs/ns.
cd ~/rk_cs
PY=~/rk_search/venv/bin/python
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
# case: s p nstarts chunk seed
CASES="6 5 200 100 501
7 6 200 100 601
8 6 300 100 602
9 7 600 100 701
10 7 600 100 702
11 8 3000 100 801"
: > out/free_jobs.txt
while read s p n ch seed; do
  $PY analysis/cs_conjecture/gen_free_starts.py $s $p $n $seed ns/data || exit 1
  for ((k=0; k<n; k+=ch)); do echo "$s $p $k $((k+ch))" >> out/free_jobs.txt; done
done <<< "$CASES"
tac out/free_jobs.txt | xargs -P ${NW:-10} -L 1 bash -c 'systemd-run --user --scope -q -p MemoryMax=4G -p MemorySwapMax=0 /usr/bin/time -v taskset -c 32-47 ~/.juliaup/bin/julia -t 1 --project=$HOME/rk_julia/jlenv_ns ns/ns_driver.jl geo $0 $1 $2 $3 out/free > out/free_$0_$1_$2.stdout 2> out/free_$0_$1_$2.err'
touch out/free.done
