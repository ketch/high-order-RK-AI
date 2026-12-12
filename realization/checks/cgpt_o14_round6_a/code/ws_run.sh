#!/bin/bash
# Workstation driver for the round-6 reproduction (checker A). Not yet run: the workstation was unreachable.
# Layout: $B/src/order14-24 (copy of cgpt/order14-24, check against ../src_manifest.sha256), $B/code (this folder),
# $B/w (build/scratch for check.sh), $B/logs, $B/pids.txt. Reads ~/rk_o14_round5_runs read-only.
# Usage: ws_run.sh build | checks | own | counts      (CPU list in CPUS, e.g. CPUS="2 3 4 5")
set -eu
B=$HOME/rk_o14_round6_a
R5=$HOME/rk_o14_round5_runs
E=$HOME/rk_msolve/env; export PKG_CONFIG_PATH=$E/lib/pkgconfig LD_RUN_PATH=$E/lib LD_LIBRARY_PATH=$E/lib   # as in the round-5 env.sh (read-only use)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
R=$B/src/order14-24/bb/round6
mkdir -p $B/logs $B/w
set -- $1 ${CPUS:-2 3 4 5}
step=$1; shift; cpus=("$@")
launch() { # tag cpu memGB command...
  tag=$1; cpu=$2; mem=$3; shift 3
  nohup setsid bash -c "cd $R && ulimit -v $((mem*1048576)) && exec taskset -c $cpu /usr/bin/time -v $*" \
     > $B/logs/$tag.log 2>&1 < /dev/null &
  echo "$tag $!" >> $B/pids.txt
}
case $step in
  build)  launch build ${cpus[0]} 16 sh check.sh $B/w build ;;
  checks) launch critical ${cpus[0]} 30 sh check.sh $B/w critical
          launch main ${cpus[1]} 30 sh check.sh $B/w main
          launch controls ${cpus[2]} 4 python3 controls.py
          launch headers ${cpus[3]} 4 python3 collect.py --headers . ;;
  own)    cc -O2 $(pkg-config --cflags flint) $B/code/discpoints.c $(pkg-config --libs flint) -o $B/w/discpoints
          cc -O2 $(pkg-config --cflags flint) $B/code/hfactor.c $(pkg-config --libs flint) -o $B/w/hfactor
          for s in Ib IIa; do python3 $B/code/bidegrees.py $B/w/$s > $B/logs/bidegrees_$s.log 2>&1; done
          head -1 $R5/work/Ib.identity > $B/w/Ib.hline; head -1 $R5/work/IIa.identity > $B/w/IIa.hline
          launch disc_Ib ${cpus[0]} 4 $B/w/discpoints $B/w/Ib $B/w/Ib.split 200 1
          launch disc_IIa ${cpus[1]} 4 $B/w/discpoints $B/w/IIa $B/w/IIa.split 200 2
          launch hfac_Ib ${cpus[2]} 16 $B/w/hfactor $B/w/Ib.hline $R/Ib.small 1 3000000 6
          launch hfac_IIa ${cpus[3]} 16 $B/w/hfactor $B/w/IIa.hline $R/IIa.small 1 3000000 6 ;;
  counts) ls $R5/verify/*.part 2>/dev/null && { echo 'queue not finished'; exit 1; }
          python3 $B/code/count_fibres.py $R5/verify > $B/logs/count_fibres.log 2>&1
          launch collect_full ${cpus[0]} 8 python3 collect.py $R5
          launch collect_counts ${cpus[1]} 4 python3 collect.py --counts $R5 ;;
esac
