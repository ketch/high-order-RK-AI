#!/bin/bash
# nn.sh q..: class I (9,11)|(9,11): pairs of ends without the condition on K (lists of ../rk_order16_30b, merged pass), inclusion test
for q in "$@"; do ./pairsinc $q 8 enum/nn_$q.txt N:1:$HOME/rk_order16_30b/enum/nok$q.txt.merged; done
