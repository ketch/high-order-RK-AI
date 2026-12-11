#!/bin/bash
# search k = 4..6 with json output, then replay k = 4..9 over Q
cd ~/rk_gamesearch
for k in 4 5 6; do venv/bin/python search.py $k 20 1 1.0 1,2,3 -1 2 1 1 res/s${k}_B20.json; done
for k in 4 5 6 7 8 9; do echo "== replay k=$k"; venv/bin/python replay_q.py res/s${k}_B20.json 1 20 res/q${k}.json; done
