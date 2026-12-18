#!/bin/bash
# after17.sh: (1) are all (9,12) ends of halves9 at q = 17 in the plane list of planes.cpp?  (2) pairs at q = 17:
# A = (9,12) ends (exact pass), N = (9,11) ends without the condition on K (merged pass of rk_order16_30b); pairs30 (equality) and pairsinc (inclusion)
./planes 17 enum/planes17_check.txt enum/h17_3.txt:0; echo "exit planes $?"
./pairs30 17 8 enum/pairs30_17.txt A:0:enum/h17_3.txt N:1:$HOME/rk_order16_30b/enum/nok17.txt.merged; echo "exit pairs30 $?"
./pairsinc 17 8 enum/pairsinc_17.txt A:0:enum/h17_3.txt N:1:$HOME/rk_order16_30b/enum/nok17.txt.merged; echo "exit pairsinc $?"
