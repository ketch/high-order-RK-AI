#!/bin/bash
# Batch 2 (core given as $1): seeds, reflection test, regeneration of the intermediate archives of reduced33-38.
D=$HOME/rk_cgpt_red38_a; core=$1; R=$D/repo$core
cd $R || exit 1
ulimit -v 16777216
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1
mkdir -p $D/seeds $D/inter
T="/usr/bin/time -f %e_s_%M_kB taskset -c $core"
$T python3 -B realization/checks/order14_nonlinear/certify.py realization/checks/order14_nonlinear/cert_s25_p14_small.txt $D/seeds/seed14.txt 195 > $D/logs/b2_seed14.log 2>&1
$T python3 -B cgpt/order33/seed18.py $D/seeds/seed18.txt > $D/logs/b2_seed18.log 2>&1
$T python3 -I $D/reflection18.py $D/seeds/seed18.txt > $D/logs/b2_reflection18.log 2>&1
for spec in "34 15" "35 16" "36 16" "37 16" "38 16" "36 17" "37 17" "38 17" "37 17 direct"; do
  set -- $spec
  name=$(echo $spec | tr " " "_")
  $T python3 -B cgpt/reduced33-38/reduce.py $1 $D/seeds $2 $D/inter $3 > $D/logs/b2_reduce_$name.log 2>&1
  echo "exit $? : reduce $spec : $(date)" >> $D/logs/status_b2.txt
  f=$(/usr/bin/grep -o 's[0-9]*_p[0-9]*_reduced_1.txt' $D/logs/b2_reduce_$name.log | tail -1)
  if [ -n "$f" ]; then cmp $D/inter/$f search/solutions/$f && echo "IDENTICAL $f ($spec)" >> $D/logs/status_b2.txt || echo "DIFFERENT $f ($spec)" >> $D/logs/status_b2.txt; mv $D/inter/$f $D/inter/${name}_$f; fi
done
echo "batch2 done $(date)" >> $D/logs/status_b2.txt
