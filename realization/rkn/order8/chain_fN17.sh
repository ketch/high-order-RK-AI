#!/bin/bash
# wait for the orphaned fN17bb msolve run (PID $1), record its summary line, then run the reversed sN queue on core 44
cd ~/rk_rkn_o8
while kill -0 $1 2>/dev/null; do sleep 30; done
f=fN17bb_65521
echo "$f rc=? time=? $(grep -h 'length of basis' ms/$f.out 2>/dev/null | tr -s ' ') tail=$(tail -c 12 ms/$f.out 2>/dev/null | tr -d '\n ') $(grep -h -E 'Maximum resident|Elapsed|Exit status' ms/$f.log | tr -s ' \t' ' ' | tr '\n' ' ') | (recorded by chain_fN17.sh)" >> ms/summary_65521.log
./runq.sh 44 65521 1800 queue_sN_rev.txt
