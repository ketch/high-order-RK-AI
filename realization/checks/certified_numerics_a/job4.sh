#!/bin/bash
# checker A, job 4: branch-1 primary decomposition etc. at a second prime below 2^29 (Singular's factorize limit)
cd ~/rk_chk_cn_a
while kill -0 $(cat job3.pid) 2>/dev/null; do sleep 10; done
PY=~/rk_o14branches/venv/bin/python
SING=~/rk_proofcheck/sing/bin/Singular
P=$($PY -c "import sympy; print(sympy.prevprime(2**28))")
echo "second prime: $P"
cd b1chk
for t in C G E; do $PY ../scripts/mk_sing.py ../data/b1_polys.txt ../data/lcD.txt b1_${t}_$P.sing $P ../scripts/tail$t.sing; done
for t in C G E; do echo "== ${t}_$P"; /usr/bin/time -f "wall %e s, peak %M kB" $SING -q b1_${t}_$P.sing 2>&1 | grep -v redefining; done
echo job4 done
