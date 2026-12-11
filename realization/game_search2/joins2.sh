#!/bin/bash
# joined systems (checker B join_b.py), first.json second.json [h2]
while read a b; do echo "== $a + $b"; venv/bin/python join_b.py res2/$a.json res2/$b.json | grep -E "RESULT|repair|zero entries|common nodes|Error"; done
