#!/bin/bash
# rational mode, wider beams and several seeds at k = 7, 8; replay over Q
cd ~/rk_gamesearch
for k in 7 8; do for s in 2 3 4 5 6 7; do
  venv/bin/python search.py $k 60 $s 1.0 1,2,3 -1 2 2 1 res/rw${k}_s$s.json | grep "^k "
  venv/bin/python replay_q.py res/rw${k}_s$s.json 1 20 res/qrw${k}_s$s.json | grep "^k \|no rational\|failed"
done; done
