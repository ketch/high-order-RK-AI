#!/bin/bash
# pause my running search (PID 811958, same core) while the counterexample hunt runs, then resume it
kill -STOP 811958
timeout 1500 python3 chk_h1cex.py 6 31 100 50 31 cex_k6_q31.json > cex_k6_q31.log 2>&1
timeout 1500 python3 chk_h1cex.py 7 31 60 50 32 cex_k7_q31.json > cex_k7_q31.log 2>&1
kill -CONT 811958
echo CEX1 DONE
