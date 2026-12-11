#!/bin/bash
# workstation: ~/rk_chk_par_a/chk ; reruns the author's check_method.py (both project testers) on the 9 new classical
# files, and linear_series.py (seeds 1, 2) + forest_random.py (seed 3) on the two linear-order files.
ulimit -v 4000000
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
M=../realization/parallel/methods; T=../realization/checks/tools
while kill -0 $(cat own.pid) 2>/dev/null; do sleep 10; done
python3 ../realization/parallel/check_method.py $M/s11_p8_d8_*.txt $M/s12_*.txt $M/s25_*.txt
echo "exit status $?"
for f in $M/s11_p8lin*.txt; do
  echo "== $f"
  python3 $T/linear_series.py $f 11 8 1
  python3 $T/linear_series.py $f 11 8 2
  python3 $T/forest_random.py $f 11 8 3 100
done
