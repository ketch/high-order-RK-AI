for p in 5 6 7 8; do python3 lemma_tests.py $p $(ls mth/s*_p${p}_d${p}_* mth/s*_p${p}lin_d${p}_* 2>/dev/null); done
echo ALLDONE
