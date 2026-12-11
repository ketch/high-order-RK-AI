#!/bin/bash
# workstation ~/rk_chk_par_a/chk: rerun of the author's round2/lemma_tests.py (Lemmas 3.3, 3.4 and d_k) on the nine new
# depth-8 tableaux and on the merged 24-stage k135 (p = 9); waits for run_ctrl2.sh.
ulimit -v 8000000
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
while kill -0 $(cat ctrl2.pid) 2>/dev/null; do sleep 10; done
M=../realization/parallel/methods
python3 $HOME/rk_parallel2/lemma_tests.py 8 $M/s11_p8_d8_*.txt $M/s12_*.txt $M/s11_p8lin*.txt
python3 $HOME/rk_parallel2/lemma_tests.py 9 s24_p9_merged_k135.txt
echo ALLDONE
