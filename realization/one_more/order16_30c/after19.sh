#!/bin/bash
# after19.sh: (1) are all (9,12) ends of halves9 at q = 19 in the plane list of planes.cpp?  (2) pairs at q = 19:
# A = (9,12) ends (exact pass), N = (9,11) ends without the condition on K (merged pass of rk_order16_30b); pairs30 (equality) and pairsinc (inclusion)
./planes 19 enum/planes19_check.txt enum/h19_3.txt:0; echo "exit planes $?"
./pairs30 19 8 enum/pairs30_19.txt A:0:enum/h19_3.txt N:1:$HOME/rk_order16_30b/enum/nok19.txt.merged; echo "exit pairs30 $?"
./pairsinc 19 8 enum/pairsinc_19.txt A:0:enum/h19_3.txt N:1:$HOME/rk_order16_30b/enum/nok19.txt.merged; echo "exit pairsinc $?"
