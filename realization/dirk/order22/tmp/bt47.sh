#!/bin/bash
# bt47.sh IN TAG LINES.. : tableaux with the tree equations (build47.jl) from solutions of pt.jl, both all-trees tests
mkdir -p built; in=$1; tag=$2; shift 2
for i in "$@"; do o=built/${tag}_$i.txt; [ -e $o ] && continue; echo "== $tag $i"; julia build47.jl $in $i $o 520 && python3 tmp/forest_random.py $o 47 22 1 130 && python3 tmp/series_test_own.py $o 47 22; done
