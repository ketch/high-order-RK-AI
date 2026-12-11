#!/bin/bash
# k = 10: warm-started beams with several seeds (special = 1), each followed by an attempt to lift over K
# usage: seeds10.sh FIRST LAST B
for s in $(seq $1 $2); do
  venv/bin/python warm.py opening/op20.json 10 $3 $s 1.0 1,2,3 -1 2 1 1 res2/w10_s${s}_B$3.json > logs/w10_s${s}_B$3.log 2>&1
  venv/bin/python lift.py opening/op20.json res2/w10_s${s}_B$3.json 1 20 res2/lift10_s${s}_B$3.json > logs/lift10_s${s}_B$3.log 2>&1
done
