#!/bin/bash
# pause my running search (child of my queue 794556, same core) while this runs, then resume it
P=$(pgrep -P 794556 python3)
[ -n "$P" ] && kill -STOP $P
echo paused $P
timeout 1200 python3 chk_h1cex.py 6 13 300 3 41 cex_rel_k6_q13.json relaxed > cex_rel_k6_q13.log 2>&1
timeout 1200 python3 chk_h1cex.py 7 31 200 20 42 cex_rel_k7_q31.json relaxed > cex_rel_k7_q31.log 2>&1
timeout 1200 python3 chk_h1cex.py 8 41 60 20 43 cex_rel_k8_q41.json relaxed > cex_rel_k8_q41.log 2>&1
[ -n "$P" ] && kill -CONT $P
echo CEX2 DONE
