#!/bin/sh
# Reproduce everything in seff6/ (laptop, about 20 s in all).  Needs FLINT (pkg-config flint), sympy, mpmath.
set -e
cd "$(dirname "$0")"
mkdir -p tmp logs data methods
[ -f tmp/ballc.so ] || cc -shared -fPIC -O2 ../../checks/orders20_23_exact/ballc.c $(pkg-config --cflags --libs flint) -o tmp/ballc.so
python3 test_bseries.py --catsym --cat9 >| logs/test_bseries.log 2>&1
python3 cert.py ../methods/s6_p6_eff_p6test_2.txt 6 --digits 4 --out m66_2 >| logs/cert_m66_2.log 2>&1
python3 cert.py ../methods/s6_p6_eff_p6test_8.txt 6 --digits 4 --out m66_8 >| logs/cert_m66_8.log 2>&1
python3 cert.py ../methods/s7_p7_eff_cat_p7s7C_11.txt 7 cat --digits 4 --out l77_11 >| logs/cert_l77_11.log 2>&1
python3 cert.py ../methods/s9_p8_eff_cat_p8s9D_3.txt 8 cat --digits 4 --out l89_3 >| logs/cert_l89_3.log 2>&1
python3 verify.py m66_2 --write methods/s6_p6_eff_cert_2.txt >| logs/verify_m66_2.log 2>&1
python3 verify.py m66_8 --write methods/s6_p6_eff_cert_8.txt >| logs/verify_m66_8.log 2>&1
python3 verify.py l77_11 --write methods/s7_p7_eff_cat_cert_11.txt >| logs/verify_l77_11.log 2>&1
python3 verify.py l89_3 --write methods/s9_p8_eff_cat_cert_3.txt >| logs/verify_l89_3.log 2>&1
python3 ../check_indep.py methods/s6_p6_eff_cert_2.txt 6 110 >| logs/indep.log 2>&1
python3 ../check_indep.py methods/s6_p6_eff_cert_8.txt 6 110 >> logs/indep.log 2>&1
python3 ../check_indep.py methods/s7_p7_eff_cat_cert_11.txt 7 110 cat >> logs/indep.log 2>&1
python3 ../check_indep.py methods/s9_p8_eff_cat_cert_3.txt 8 110 cat >> logs/indep.log 2>&1
python3 cert.py ../methods/s11_p9_eff_vpcat_p9s11r20_1.txt 9 cat --rank-only >| logs/rank_l911.log 2>&1
for k in 1 2 3 4; do python3 cert.py ../methods/s9_p8_eff_cat_p8s9D_$k.txt 8 cat --rank-only; done >| logs/rank_l89.log 2>&1
grep -h "PASSED\|FAILED" logs/cert_*.log
cat logs/indep.log
