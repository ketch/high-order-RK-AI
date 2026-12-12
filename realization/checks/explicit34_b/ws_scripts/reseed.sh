#!/bin/bash
# reseed.sh SEEDTAG: build12d.py for zeros 1 and 59 with the seed data/s47_SEEDTAG.txt; then forest_random.py (seed 4711, 160 digits) through order 35
cd ~/rk_chk34b/w; s=$1; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for t in 1 59; do
  python3 -B build12d.py rb/B34a_$t.json data/k17T1.json data/s47_$s.txt rb/B34a_${t}_$s.txt 0 > rb/B34a_${t}_$s.buildd.log 2>&1 || { echo "build $t failed"; continue; }
done
for t in 1 59; do python3 -B tools/forest_random.py rb/B34a_${t}_$s.txt 131 35 4711 160 > logs/forest_B34a_${t}_$s.log 2>&1; done
echo END
