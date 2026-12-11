#!/bin/bash
# Reproduce branches 1 and 4 (see NOTES.md).  Run on the workstation (msolve 0.11, Singular 4.4,
# python with sympy >= 1.13 and python-flint >= 0.9).  Times are single-core times measured
# 2026-12-09; the whole script needs about 3 hours on one core (about 1 hour with the four
# eliminant workers in parallel).  Environment:
#   MSOLVE   msolve binary              (default ~/rk_msolve/inst/bin/msolve)
#   SINGULAR Singular binary            (default ~/rk_proofcheck/sing/bin/Singular)
#   PY       python                     (default python3)
#   FLINTDIR prefix of a FLINT installation for quotient.so (default ~/rk_msolve/env)
# One thread per process.  The ChatGPT programs used are the copies in cgpt_copy/.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
MSOLVE=${MSOLVE:-$HOME/rk_msolve/inst/bin/msolve}
SINGULAR=${SINGULAR:-$HOME/rk_proofcheck/sing/bin/Singular}
PY=${PY:-python3}
FLINTDIR=${FLINTDIR:-$HOME/rk_msolve/env}
mkdir -p "$HERE/run" && cd "$HERE/run"
rm -rf cgpt_copy && cp -r "$HERE/cgpt_copy" . && cp "$HERE"/b1/*.py "$HERE"/b1/*.sing "$HERE"/bb/*.py . && rm -rf demo && cp -r "$HERE/b1/demo" .
cc -std=c11 -shared -fPIC -O2 -I"$FLINTDIR/include" cgpt_copy/quotient.c -L"$FLINTDIR/lib" \
   -Wl,-rpath,"$FLINTDIR/lib" -lflint -lgmp -o quotient.so
mkdir -p work elim
# msolve is called as ~/rk_msolve/inst/bin/msolve inside run_mod.py and b1_msolve_worker.py.

## Branch 1 (README Sec. 8)
$PY gen_b1.py b1_polys.txt                         # W, D, E, D_Y(X), Delta, P1 (ChatGPT's routines)
cp "$HERE/b1/b1_polys_sat.txt" "$HERE/b1/lcD.txt" .  # + T c Y (Y-c) lc_Y(D) - 1 (see NOTES.md)
$PY msolve_bigint_demo.py                          # msolve misreads integers above 2^63 (needs b1/demo)
$SINGULAR -q sing_b1_sat.sing                      # [M] dim 1, saturated vdim 252, b-eliminant degree 97
for k in 0 1 2; do $PY b1_msolve_worker.py $k 3 15; done   # [M] 45 primes, about 2.5 min each
$PY b1_combine.py b1_e.txt                         # reconstruction of e(b), degree 97
$PY b1_orbits.py b1_e.txt | tee b1_orbits.log      # [X] seven orbits, opposite end fails all 8 tests
PSTART=3001 $PY b1_orbits.py b1_e.txt | tee b1_orbits_second_places.log
$PY b1_control.py b1_e.txt | tee b1_control.log    # [M] positive control on the encodings

## Branch 4 (README Secs. 3, 5, 9)
$PY control_bridge.py | tee control_bridge.log     # [M] README's algebraic control
$PY check_state_identities.py                      # [X] state relations vs README's identities
$PY run_mod.py 1073741827 1500 none Ia/Ia/order=fl Ia/Ia/order=fl/omit=localG Ia/Ia/order=fl/omit=localF,localG
$PY run_mod.py 1073741789 1500 none Ia/Ia/order=fl
# The seven open pairs (see NOTES.md for the outcome and memory use of each run):
$PY run_mod.py 1073741827 6000 none Ia/IIb/order=fl Ib/Ib/order=fl Ib/IIa/order=fl Ib/IIb/order=fl \
    IIa/IIa/order=fl IIa/IIb/order=fl IIb/IIb/order=fl

## Branch 1, exact completeness (see NOTES.md, "Exact route to completeness"); hours of CPU
$SINGULAR -q b1_R1.sing                                       # R1 = Res_X(D_Y(X), Delta) over Q -> R1_Q.txt
mkdir -p gbp
$PY - <<'PYEOF'
import sympy
ps=[]; q=2**30
while len(ps)<780: q=sympy.prevprime(q); ps.append(q)
ps=ps[180:]
for k in range(10): open("primes_%d.txt"%k,"w").write(",".join(str(p) for p in ps[k::10][:60]))
PYEOF
for k in 0 1 2 3 4 5 6 7 8 9; do $SINGULAR -q -c "string PRIMESFILE=\"primes_$k.txt\";" b1_gbmodp_worker.sing; done
$PY b1_gb_bits.py
cp "$HERE/b1/b1_exact_chain.sh" . && PY=$PY SINGULAR=$SINGULAR ./b1_exact_chain.sh
