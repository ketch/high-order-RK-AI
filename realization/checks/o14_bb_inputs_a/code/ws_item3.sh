#!/bin/bash
# Checker A, B-B inputs, item 3 (ChatGPT's exact verifier bb/round5/exact.cpp for I-beta and II-alpha).
# Usage: ws_item3.sh build | negctl STATE CPU | dump CPU | julia STATE CPU A0...
# Reads ~/rk_o14_round5_runs/work/{Ib,IIa}{,.identity} read-only; corrupted copies go to B/w/item3 (deleted after).
set -eu
B=$HOME/rk_o14_bb_inputs_a
R5=$HOME/rk_o14_round5_runs/work
E=$HOME/rk_msolve/env; export PKG_CONFIG_PATH=$E/lib/pkgconfig LD_RUN_PATH=$E/lib LD_LIBRARY_PATH=$E/lib
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
S=$B/src/order14-24
W=$B/w/item3
mkdir -p $W $B/logs
launch() { # tag cpu memGB command (a string run by bash)
  tag=$1; cpu=$2; mem=$3; shift 3
  nohup setsid bash -c "ulimit -v $((mem*1048576)) && cd $W && $*" > $B/logs/$tag.log 2>&1 < /dev/null &
  echo "$tag $!" >> $B/pids.txt
}
case $1 in
  build)
    d=$S/bb/round5
    # exactly the flags of bb/round5/build.sh (assertions enabled, -O2)
    c++ -std=c++17 -O2 $(pkg-config --cflags flint) $d/exact.cpp $(pkg-config --libs flint) -lgmpxx -lgmp -o $W/exact
    c++ -std=c++17 -O2 -I$d $(pkg-config --cflags flint) $B/code/exact_dump.cpp $(pkg-config --libs flint) -lgmpxx -lgmp -o $W/exact_dump
    cmp $R5/Ib $W/../Ib.table 2>/dev/null || true
    sha256sum $R5/Ib $R5/IIa $d/exact.cpp $d/operators.hpp
    echo built ;;
  negctl)
    st=$2; cpu=$3
    # line of the first term of the n_3 form (forms[7]) in the table, for the table corruption
    tl=$(python3 -c "
import sys
L=open('$R5/$st').read().split('\n');pos=0
for k in range(11):
    if k==7: print(pos+1); break
    n=int(L[pos]); pos+=1+n
")
    cmd="set -x; python3 $B/code/corrupt.py $R5/$st.identity $st.U0.identity 1 100 1 && \
python3 $B/code/corrupt.py $R5/$st.identity $st.H.identity 0 50 1 && \
python3 $B/code/corrupt.py $R5/$st.identity $st.U53.identity 54 lastnz -1 && \
python3 $B/code/corrupt.py $R5/$st $st.n3.table $tl 2 1 && \
for run in 'orig $R5/$st $R5/$st.identity' 'U0 $R5/$st $st.U0.identity' 'H $R5/$st $st.H.identity' \
           'U53 $R5/$st $st.U53.identity' 'n3table $st.n3.table $R5/$st.identity'; do set -- \$run; \
  echo \"=== \$1\"; /usr/bin/time -v taskset -c $cpu ./exact \$2 \$3 1 2; echo \"=== exit status \$?\"; done; \
rm -f $st.U0.identity $st.H.identity $st.U53.identity; echo '=== negctl done'"
    launch item3_negctl_$st $cpu 12 "$cmd" ;;
  dump)
    cpu=$2
    cmd="for st in Ib IIa; do echo \"=== \$st\"; /usr/bin/time -v taskset -c $cpu ./exact_dump $R5/\$st $R5/\$st.identity 0 8 > dump_\$st.txt; echo \"=== exit \$?\"; /usr/bin/grep -v -E '^(TAU|C|T) ' dump_\$st.txt; done; echo '=== dump done'"
    launch item3_dump $cpu 12 "$cmd" ;;
  julia)
    st=$2; cpu=$3; shift 3
    mkdir -p $B/code/b6
    cp -n $HOME/rk_chk_o14r6_b/code/{src6.jl,core.jl,iibtest.jl} $B/code/b6/
    cmd="/usr/bin/time -v taskset -c $cpu $HOME/.juliaup/bin/julia --project=$HOME/rk_chk_o14r6_b/env $B/code/tau_julia.jl $B/code/b6 $st $R5/$st $R5/$st.identity $W/julia_tau_$st.txt $*; echo '=== julia done'"
    launch item3_julia_$st $cpu 16 "$cmd" ;;
esac
