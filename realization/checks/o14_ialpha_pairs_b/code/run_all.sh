#!/bin/sh
# Checker B: reproduce every log (laptop; each step well under a minute and 200 MB). Run from the check folder.
set -e
R=../../..
E=$R/cgpt/order14-24/bb/round5
CURVE=../o14_round5_b/data/curve_QQ.txt
export PYTHONPATH=code
python3 code/explore_source.py >| logs/explore_source.log
python3 code/openings.py ../../one_more/order14_24_ialpha_pairs/data/opening_relations.json >| logs/openings.log
python3 code/opening_controls.py >| logs/opening_controls.log
python3 code/source_eqs.py >| logs/source_eqs.log
python3 code/control_sec9.py >| logs/control_sec9.log
python3 code/control_planted_pipeline.py >| logs/control_planted_pipeline.log
python3 code/scan_primes.py $E/ia-eliminant.txt 1000003 6 >| logs/scan_primes.log
for pd in 1000003:522782 1000037:442694 1000081:118191 1000099:18567 1000099:274231 1000117:8654 1000117:51632 1000117:601423; do
  p=${pd%%:*}; d=${pd##*:}
  python3 code/place.py $E/ia-eliminant.txt $CURVE $E/ia-inverse.txt.gz $p place:$d >| logs/place_${p}_${d}.log
done
: >| logs/ddf.log
for p in 1000003 1000037 1000081; do
  python3 code/ddf.py $E/ia-eliminant.txt $p >> logs/ddf.log
  python3 code/place.py $E/ia-eliminant.txt $CURVE $E/ia-inverse.txt.gz $p algebra >| logs/algebra_$p.log
done
python3 code/algebra_vs_place.py 1000037 442694 >| logs/algebra_vs_place.log
echo done
