#!/bin/bash
# Rerun all checks of this folder (sympy only, laptop, a few seconds in all). Logs go to ../logs/.
set -e
cd "$(dirname "$0")"
for s in s1_lemma1 s2_typeA s3_typeB; do
  python3 "$s.py" >| "../logs/$s.log" 2>&1
  tail -1 "../logs/$s.log"
done
