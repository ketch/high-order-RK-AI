#!/bin/sh
# From-scratch regeneration: ChatGPT's programs in modes slice -> refine -> box -> output/join, with no stored chart or box
# (run.sh replays the stored ones). Same steps and arguments as run.sh otherwise. Run in WORK; output in $WORK/regen.
set -eu
D=$PWD; R=$D/repo; w=$D/regen; rm -rf $w; mkdir -p $w
export BALLC=$w/ball.so PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1
cd $R
cc -shared -fPIC -O2 cgpt/exact33-34/matrix.c $(pkg-config --cflags --libs flint) -o $BALLC
here=cgpt/certify-records-28-32; share=cgpt/exact33-34
opening() { python3 -B $share/open.py "$2" "$w/erk${p}_${s}_$1-open.json"; }
tail_() { for m in slice refine box join; do python3 -B $share/correct.py $w $1 $m; done; cmp $w/s${s}_p${p}_exact$1.txt $here/tableaux/s${s}_p${p}_exact$1.txt && echo "REGEN identical export $1"; }
for p in 28 31; do
  if [ $p = 28 ]; then tag=b28w_1; s=88; else tag=j31P_94; s=107; fi
  for m in slice refine box output; do python3 -B $here/predictor.py $w $p $m; done
  opening $tag realization/moderate/explicit13/methods/erk${p}_${s}_a.txt
  tail_ $tag
done
p=32; s=115
python3 -B cgpt/order33/seed18.py $w/seed18.txt
python3 -B $here/recover32.py $w 231 first
for m in slice refine box output; do python3 -B $share/predict.py $w k15_recovered $m; done
python3 -B $share/forward.py $w k15_recovered
cp $w/k15_recovered-predictor.json $w/pred32-predictor.json
for line in 120 231; do
  opening Z32s_$line realization/diag32/methods/erk32_115_Z32s_${line}d.txt
  python3 -B $here/recover32.py $w $line second
  tail_ Z32s_$line
done
for f in $here/certificates/*.json; do b=$(basename $f); if cmp -s $f $w/$b; then echo "REGEN identical $b"; else echo "REGEN differs $b"; fi; done
