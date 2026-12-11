#!/bin/bash
ulimit -v 4000000
while kill -0 $(cat lemtest.pid) 2>/dev/null; do sleep 5; done
python3 own_check2.py 9 ctrl/s19_p9lin_d10_k38.txt ctrl/s19_p9lin_d10_k53.txt ctrl/s25_p9lin_d9_w3_k10.txt
python3 own_check2.py 9 s24_p9_merged_k135.txt
echo ALLDONE
