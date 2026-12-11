#!/bin/bash
# rational-only special nodes (special = 2): search, then replay over Q
cd ~/rk_gamesearch
for k in $@; do
  venv/bin/python search.py $k 20 1 1.0 1,2,3 -1 2 2 1 res/r${k}_B20.json
  echo "== replay k=$k"; venv/bin/python replay_q.py res/r${k}_B20.json 1 20 res/qr${k}.json
done
