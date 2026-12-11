#!/bin/bash
# checker A, job 1: calibration reruns (kind A Ia/IIa, kind B br1/br2), exact cross-checks, counterexamples
set -u
cd ~/rk_chk_cn_a
PY=~/rk_o14branches/venv/bin/python
SING=~/rk_proofcheck/sing/bin/Singular
export JULIA_DEPOT_PATH=~/rk_chk_cn_a/depot:~/rk_certnum/depot
JL="~/.juliaup/bin/julia --project=~/rk_chk_cn_a/env"
echo "#### regenerate kind A systems"
mkdir -p regen && $PY scripts/kindA_sys2.py regen
for s in Ia IIa Ib IIb; do cmp regen/kindA2_$s.sys calib/kindA2_$s.sys && echo "kindA2_$s.sys identical to author's"; done
cd calib
echo "#### degrees in (P^1)^n: two primes and characteristic 0"
for s in kindA2_Ia kindA2_IIa kindB_br1 kindB_br2; do
  for p in 536870909 2147483647 0; do
    $PY ../scripts/degmulti.py $s.sys $p d_${s}_$p.sing && echo "== $s p=$p" && $SING -q d_${s}_$p.sing
  done
done
echo "#### exact local multiplicities over Q"
$PY ../scripts/chart_sing.py kindA2_IIa.sys IIa_loc_chk.sing u ../scripts/tail_IIa_loc.sing && $SING -q IIa_loc_chk.sing
$PY ../scripts/chart_sing.py kindA2_IIa.sys IIa_inf_chk.sing u ../scripts/tail_IIa_inf.sing && $SING -q IIa_inf_chk.sing
$PY ../scripts/chart_sing.py kindB_br1.sys kB_loc_chk.sing k,s ../scripts/tail_kB_loc.sing && $SING -q kB_loc_chk.sing
echo "#### certification reruns"
for a in "kindA2_Ia.sys cA_Ia polyhedral" "kindA2_IIa.sys cA_IIa polyhedral u" "kindA2_IIa.sys cA_IIa_aff polyhedral" "kindB_br1.sys cB_br1 polyhedral" "kindB_br2.sys cB_br2 polyhedral"; do
  echo "== $a"; /usr/bin/time -f "wall %e s, peak %M kB" $JL ../scripts/solve_cert.jl $a
done
echo "job1 done"
