#!/bin/bash
cd ~/rk_chk_cn_a
while kill -0 $(cat job2.pid) 2>/dev/null; do sleep 10; done
SING=~/rk_proofcheck/sing/bin/Singular
~/rk_o14branches/venv/bin/python mk_excl.py
for s in kindA2_Ia kindA2_IIa kindB_br1 kindB_br2; do $SING -q excl_$s.sing; done
echo job3 done
