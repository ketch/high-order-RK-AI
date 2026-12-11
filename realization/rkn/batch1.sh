#!/bin/bash
# batch1: sequential searches on one core; argument = tag; then list of "p s nstarts tlim seed mode"
tag=$1; shift
for job in "$@"; do
  set -- $job
  python3 search_rkn.py $1 $2 $3 $4 $5 $6 sols > logs/${tag}_p$1_s$2_$6_$5.log 2>&1
done
