#!/bin/bash
# checker A, job 2 (after job 1): counterexamples, certlib unit tests, branch-1 spot checks at a second prime
set -u
cd ~/rk_chk_cn_a
while kill -0 $(cat job1.pid) 2>/dev/null; do sleep 10; done
PY=~/rk_o14branches/venv/bin/python
SING=~/rk_proofcheck/sing/bin/Singular
export JULIA_DEPOT_PATH=~/rk_chk_cn_a/depot:~/rk_certnum/depot
JL="~/.juliaup/bin/julia --project=~/rk_chk_cn_a/env"
echo "#### counterexamples"; $SING -q ce.sing
echo "#### certlib unit tests"; $JL test_cert.jl && $PY cmp_vals.py
echo "#### branch 1"
mkdir -p b1chk; cd b1chk
for p in 2147483647 536870909; do
  for t in B C G E; do
    $PY ../scripts/mk_sing.py ../data/b1_polys.txt ../data/lcD.txt b1_${t}_$p.sing $p ../scripts/tail$t.sing
  done
done
for job in C_2147483647 B_2147483647 G_2147483647 E_2147483647 C_536870909; do
  echo "== $job"; /usr/bin/time -f "wall %e s, peak %M kB" $SING -q b1_$job.sing
done
echo "job2 done"
