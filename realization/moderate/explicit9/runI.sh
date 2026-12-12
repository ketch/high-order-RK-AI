#!/bin/bash
# as runH.sh
while read -r c t w o K mk s n f m l fo rr; do [ -z "$c" ] && continue; FORM=$fo RR=$rr ./piped.sh $c $t $w $o $K $mk $s $n $f $m $l; done <<LIST
18 I29a TTt 5 13 data/marks13_A1.txt 31 95 data/k13_A1.json ../../../search/solutions/s31_p16_realization_first.txt 20000 fit 1.2
19 I29b TTt 5 13 data/marks13_A1.txt 32 95 data/k13_A1.json ../../../search/solutions/s31_p16_realization_first.txt 20000 proj 1.2
20 I29c TEt 5 13 data/marks13_A1.txt 33 94 data/k13_A1.json ../../../search/solutions/s31_p16_realization_first.txt 20000 fit 1
29 I30a TTTt 5 13 data/marks13_A1.txt 34 101 data/k13_A1.json ../../../search/solutions/s31_p16_realization_first.txt 20000 fit 1.2
31 I30b TTTt 5 13 data/marks13_A1.txt 35 101 data/k13_A1.json ../../../search/solutions/s31_p16_realization_first.txt 20000 tls 1
50 I31a TEPt 5 14 data/marks14_E1.txt 36 107 data/k14_E1.json ../../../search/solutions/s31_p16_realization_first.txt 20000 fit 1.2
52 I28a TEp 5 12 data/marks12_B1.txt 37 88 data/k12_B1.json ../../../search/solutions/s25_p14_realization_minerr.txt 20000 fit 1.2
LIST
