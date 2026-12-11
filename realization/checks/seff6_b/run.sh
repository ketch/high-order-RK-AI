#!/bin/sh
# Checker B for realization/effective_order/seff6 (2026-12-11). Reproduce:
#   PY = a Python 3 with python-flint (0.9), mpmath, numpy, scipy; plain python3 with sympy for tests_b.py.
# Laptop: exact tests (under 1 s) and the normalization test.
set -e
python3 tests_b.py > logs/tests_b.log 2>&1
python3 normalization_b.py > logs/normalization_b.log 2>&1
# Certificates (each case 1-40 s, one core, < 1 GB); ran on the workstation, pinned to one core:
PY=${PY:-python3}
for c in m66_2 m66_8 l77_11 l89_3; do
  $PY run_cert.py $c --controls > /dev/null 2>&1    # writes logs/cert_$c.log, data/box_$c.json
  $PY order_b.py $c > /dev/null 2>&1                # writes logs/order_$c.log (needs data/box_$c.json)
done
# The project's independent residual check of checker B's own-fixed methods (110 digits):
cd ../../effective_order
for f in s6_p6_eff_chkB_own_2 s6_p6_eff_chkB_own_8; do python3 check_indep.py ../checks/seff6_b/methods/$f.txt 6 110; done
python3 check_indep.py ../checks/seff6_b/methods/s7_p7_cat_eff_chkB_own_11.txt 7 110 cat
python3 check_indep.py ../checks/seff6_b/methods/s9_p8_cat_eff_chkB_own_3.txt 8 110 cat
