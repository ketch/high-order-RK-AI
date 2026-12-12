#!/bin/bash
# follow_s.sh: waits for 3 zeros of B34s, stops B34s (PID given), then post-processes zero 1 on core 30 (rk_explicit34)
cd ~/rk_explicit34/w; pid=$1
until [ -s data/B34s.zeros.jsonl ] && [ $(wc -l < data/B34s.zeros.jsonl) -ge 3 ]; do ps -p $pid > /dev/null || exit 1; sleep 30; done
kids=$(ps -o pid= --ppid $pid); kill $pid $kids; sleep 5; cp data/B34s.zeros.jsonl data/B34s.zeros_final.jsonl
echo "stopped $pid $kids at $(date)"
./rs.sh 30 10800 logs/post_B34s_1.log ./postX.sh B34s 1 data/k17S.json data/s39_p18_realization_first.txt 131 34 hpr.jl redup
