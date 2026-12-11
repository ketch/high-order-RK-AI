#!/bin/bash
# Checker B of game_search2: scale the parts (own scale_c.py), verify the scaled parts (verify_c.py), join them
# with join_b_dump.py (copy of game_search_b/join_b.py plus a dump), and check the joined tableaux with linchk.py.
cd ~/rk_chk_gs2_b
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY=~/rk_gamesearch2/venv/bin/python
mkdir -p scaled joined
for f in w10_s3_B20 wm12_B60 wm14_B120 wm20; do
  [ -f scaled/${f}_s.json ] || $PY scale_c.py data/$f.json scaled/${f}_s.json 7919
done
for f in wm13 wm16_B60 wm20; do
  [ -f scaled/${f}_t.json ] || $PY scale_c.py data/$f.json scaled/${f}_t.json 104729
done
[ -f scaled/wm14_B120_a3.json ] || $PY scale_c.py data/wm14_B120.json scaled/wm14_B120_a3.json 3
[ -f scaled/wm16_B60_a5.json ] || $PY scale_c.py data/wm16_B60.json scaled/wm16_B60_a5.json 5
echo "== verify scaled parts"
$PY verify_c.py scaled/*.json | cut -c1-260
echo "== RK4 control"
$PY linchk.py rk4.json 50
while read name a b; do
  echo "== join $name: $a + $b"
  JOIN_OUT=joined/$name.json $PY join_b_dump.py scaled/$a.json scaled/$b.json | grep -E "RESULT|repair|zero entries|common nodes|Error"
  $PY linchk.py joined/$name.json 100
done <<LIST
J25 w10_s3_B20_s wm13_t
J27 wm12_B60_s wm13_t
J32 wm14_B120_s wm16_B60_t
J32alt wm14_B120_a3 wm16_B60_a5
J42 wm20_s wm20_t
LIST
echo "== negative control: J27 with one entry of b changed"
$PY -c "
import json; d=json.load(open('joined/J27.json')); d['b'][40]=(d['b'][40]+1)%d['P']; json.dump(d,open('joined/J27_bad.json','w'))"
$PY linchk.py joined/J27_bad.json 50
echo DONE
