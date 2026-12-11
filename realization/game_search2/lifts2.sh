#!/bin/bash
# wait for joinsC on this core, then lift the chain-only systems at k = 11 and 13
while pgrep -f "joins2.sh" > /dev/null; do sleep 20; done
venv/bin/python lift.py opening/op20.json res2/wm11_B60.json 1 20 res2/lift11.json > logs/lift11.log 2>&1
venv/bin/python lift.py opening/op20.json res2/wm13.json 1 20 res2/lift13.json > logs/lift13.log 2>&1
