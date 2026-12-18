#!/bin/bash
# ctl12.sh: control for pairsinc: order 12 with 19 stages at q = 31 (O30: 15 pairs with pairs30)
export ALLPTS=1
./halves9 31 6 9 3 enum/c31_9.txt && ./halves9 31 6 10 3 enum/c31_10.txt && ./pairs30 31 6 enum/c31_pairs30.txt A:0:enum/c31_9.txt B:0:enum/c31_10.txt && ./pairsinc 31 6 enum/c31_pairsinc.txt A:0:enum/c31_9.txt B:0:enum/c31_10.txt
