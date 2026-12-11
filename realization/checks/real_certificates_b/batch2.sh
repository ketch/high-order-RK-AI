#!/bin/bash
cd ~/rk_chk_real_b
# waits for batch_full to finish (same core)
while kill -0 801783 2>/dev/null; do sleep 20; done
python3 count_check.py > logs/count_check.log 2>&1
python3 sos_check.py > logs/sos_check.log 2>&1
for fp in s7_p5_rational:5 s7_p5_positive_rational:5 s13_p5_chain_rational:5 s22_p6_chain_rational:6 s38_p7_chain_rational:7 order8_s11:8 s60_p8_chain_rational:8 s91_p9_chain_rational:9 order10_s16:10 order10:10 s131_p10_chain_rational:10 order11_s19:11 order11:11 order12:12 order13:13 order14:14; do
  f=${fp%%:*}; p=${fp##*:}
  timeout 1800 python3 test_exact.py exact/$f.txt $p > logs/exact_$f.log 2>&1
done
echo batch2 done
