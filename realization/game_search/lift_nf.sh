#!/bin/bash
# replay the k = 7..10 systems (all special nodes) over Q or a number field
cd ~/rk_gamesearch
for k in 7 8 9 10; do echo "== replay k=$k"; venv/bin/python replay_q.py res/s${k}_B20.json 1 20 res/qnf${k}.json; done
