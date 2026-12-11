#!/bin/bash
P=$(pgrep -P 794556 python3)
[ -n "$P" ] && kill -STOP $P
echo paused $P
timeout 900 python3 chk_h1cex.py 7 31 60 1 52 cex_rel2_k7_q31.json relaxed > cex_rel2_k7_q31.log 2>&1
[ -n "$P" ] && kill -CONT $P
echo CEX3 DONE
