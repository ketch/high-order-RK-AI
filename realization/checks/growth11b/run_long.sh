#!/bin/bash
# one core, about 1.5 hours
ulimit -v 2000000
export OMP_NUM_THREADS=1
T="taskset -c 30"
for P in 19 23; do $T timeout 900 ./plane $P 13 f 66 78; $T timeout 900 ./plane $P 13 f 0 66; done
$T ./stages 7 aabb 5 0 0 1 600
$T ./stages 7 aabbrrrM 5 0 0 1 300 1 0.02
for t in aabbrrM ababrrM abbarrM aabrbrM abarbrM abrabrM; do $T ./stages 7 $t 5 0 0 2 240 0 0.004; done
for t in aabbrrM ababrrM abbarrM aabrbrM abarbrM abrabrM aabbrrrM; do $T ./stages 5 $t 5 0 0 3 240 0 0.02; done
