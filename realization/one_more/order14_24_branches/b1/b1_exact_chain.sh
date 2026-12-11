#!/bin/bash
# Exact completeness chain for branch 1 (NOTES.md, Status of branch 1): reconstruction of the
# Groebner basis of homog(I'), Singular's final test, dehomogenization, exact saturation by m,
# FGLM, comparison of the b-eliminant with e(b).  Run in the workstation folder after the
# b1_gbmodp_worker.sing runs.  One core.
set -e
SING=${SINGULAR:-$HOME/rk_proofcheck/sing/bin/Singular}
PY=${PY:-venv/bin/python}
$PY b1_gb_crt.py b1_homog_Ip_GB_rec.txt
$PY b1_gb_verify.py
$SING -q b1_gb_verify.sing
test -s b1_homog_Ip_GB_mine.txt
$SING -q b1_dehom.sing
$PY b1_post_sat.py b1_Ip_dehom.txt Y,c,b b1_post_exact.sing
$SING -q b1_post_exact.sing
echo CHAIN_DONE
