#!/bin/bash
# pipelines with redq.jl, rsq.jl, all equations at once (piped.sh): CORE TAG WORD openings K marks seed stages first-part seed-method seconds FORM RR
while read -r c t w o K mk s n f m l fo rr; do [ -z "$c" ] && continue; FORM=$fo RR=$rr ./piped.sh $c $t $w $o $K $mk $s $n $f $m $l; done <<LIST
12 H29d TEt 5 13 data/marks13_A1.txt 4 94 data/k13_A1.json ../../../search/solutions/s31_p16_realization_first.txt 20000 fit 1.2
13 H29e TEt 5 13 data/marks13_A1.txt 5 94 data/k13_A1.json ../../../search/solutions/s31_p16_realization_first.txt 20000 tls 1
14 H29f TEt 5 13 data/marks13_A1.txt 6 94 data/k13_A1.json ../../../search/solutions/s31_p16_realization_first.txt 20000 proj 1.2
15 H30a TEPt 5 13 data/marks13_A1.txt 7 100 data/k13_A1.json ../../../search/solutions/s31_p16_realization_first.txt 20000 fit 1.2
25 H30b TEPt 5 13 data/marks13_A1.txt 8 100 data/k13_A1.json ../../../search/solutions/s31_p16_realization_first.txt 20000 tls 1
LIST
