#!/bin/bash
# pipelines with redk.jl: CORE TAG WORD openings K marks seed stages first-part seed-method seconds TRY STEP
while read -r c t w o K mk s n f m l tr st; do [ -z "$c" ] && continue; TRY=$tr STEP=$st ./pipek.sh $c $t $w $o $K $mk $s $n $f $m $l; done <<LIST
12 C29a TEt 5 13 data/marks13_A1.txt 1 94 data/k13_A1.json ../../../search/solutions/s31_p16_realization_first.txt 20000 10 .3
13 C29b TEt 5 13 data/marks13_A1.txt 2 94 data/k13_A1.json ../../../search/solutions/s31_p16_realization_first.txt 20000 20 .5
14 C29c TEt 5 13 data/marks13_A1.txt 3 94 data/k13_A1.json ../../../search/solutions/s31_p16_realization_first.txt 20000 10 .15
15 C29d TEt 5 13 data/marks13_A1.txt 4 94 data/k13_A1.json ../../../search/solutions/s31_p16_realization_first.txt 20000 5 .3
16 C29e TEt all 13 data/marks13_A1.txt 5 94 data/k13_A1.json ../../../search/solutions/s31_p16_realization_first.txt 20000 10 .3
17 C29f TEt 5 13 data/marks13_A1.txt 6 94 data/k13_A1.json ../../../search/solutions/s31_p16_realization_first.txt 20000 20 .3
18 C30a TEPt 5 13 data/marks13_A1.txt 1 100 data/k13_A1.json ../../../search/solutions/s31_p16_realization_first.txt 20000 10 .3
19 C30b TEPt 5 13 data/marks13_A1.txt 2 100 data/k13_A1.json ../../../search/solutions/s31_p16_realization_first.txt 20000 20 .5
20 C30c TEPt 5 13 data/marks13_A1.txt 3 100 data/k13_A1.json ../../../search/solutions/s31_p16_realization_first.txt 20000 10 .15
21 C30d TEPt 5 13 data/marks13_A1.txt 4 100 data/k13_A1.json ../../../search/solutions/s31_p16_realization_first.txt 20000 5 .3
22 C31a TEPt 5 14 data/marks14_E1.txt 1 107 data/k14_E1.json ../../../search/solutions/s31_p16_realization_first.txt 20000 10 .3
24 C31b TEPt 5 14 data/marks14_E1.txt 2 107 data/k14_E1.json ../../../search/solutions/s31_p16_realization_first.txt 20000 20 .5
26 C31c TEPt 5 14 data/marks14_E1.txt 3 107 data/k14_E1.json ../../../search/solutions/s31_p16_realization_first.txt 20000 10 .15
28 C32a TEPTt 5 14 data/marks14_E1.txt 1 114 data/k14_E1.json ../../../search/solutions/s31_p16_realization_first.txt 20000 10 .3
29 C32b TEPTt 5 14 data/marks14_E1.txt 2 114 data/k14_E1.json ../../../search/solutions/s31_p16_realization_first.txt 20000 20 .5
60 C26a Tt 5 11 data/marks11_C1b.txt 1 76 data/k11_C1b.json ../../../search/solutions/s19_p12_realization_smallcoef.txt 20000 10 .3
31 C28a TEp 5 12 data/marks12_B1.txt 1 88 data/k12_B1.json ../../../search/solutions/s25_p14_realization_minerr.txt 20000 10 .3
23 C28b TEp 5 12 data/marks12_B1.txt 2 88 data/k12_B1.json ../../../search/solutions/s25_p14_realization_minerr.txt 20000 10 .5
51 C28c TEp 5 12 data/marks12_B1.txt 3 88 data/k12_B1.json ../../../search/solutions/s25_p14_realization_minerr.txt 20000 20 .5
52 C28d TEp 5 12 data/marks12_B1.txt 4 88 data/k12_B1.json ../../../search/solutions/s25_p14_realization_minerr.txt 20000 5 .3
LIST
