#!/bin/bash
# lt.sh IN TAG LINES.. : tableaux without the tree equations (build47.jl ... lin), words (linear problems) and all rooted trees
mkdir -p built; in=$1; tag=$2; shift 2
for i in "$@"; do o=built/${tag}_$i.txt; [ -e $o ] && continue; echo "== $tag $i"; julia build47.jl $in $i $o 520 lin && python3 check_words.py $o 47 22 && python3 tmp/forest_random.py $o 47 22 1 130; done
