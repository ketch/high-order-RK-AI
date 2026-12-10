#!/bin/bash
# wt.sh SECONDS: waits until a zero, a method or a first part appears, or SECONDS have passed; then prints st.sh
cd ~/rk_explicit32; t0=$(date +%s); n0=$(cat data/*.zeros.jsonl data/W33*.zeros.jsonl data/X33*.zeros.jsonl data/Y32*.zeros.jsonl  2>/dev/null | wc -l); m0=$(ls methods | wc -l)
while [ $(( $(date +%s) - t0 )) -lt $1 ]; do n=$(cat data/*.zeros.jsonl data/W33*.zeros.jsonl data/X33*.zeros.jsonl data/Y32*.zeros.jsonl  2>/dev/null | wc -l); m=$(ls methods | wc -l); [ $n -gt $n0 ] && break; [ $m -gt $m0 ] && break; sleep 20; done
./st.sh
