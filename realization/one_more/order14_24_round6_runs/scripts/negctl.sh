#!/bin/sh
# usage: negctl.sh KIND   (KIND = traces, char or replay)
# Negative controls at full size: copy the work directory's sample files (or points JSON) into negctl-KIND/,
# change one value by 1 modulo p, and rerun ChatGPT's fit, charfit or replay on the copy. Each must fail.
set -eu
R=$HOME/rk_o14_round6_iib; . $R/env.sh
kind=$1; p=1000003; N=$R/negctl-$kind
rm -rf $N; mkdir -p $N
for f in p.so q.so r.so interp.so; do ln -s $W/$f $N/$f; done
case $kind in
  traces|char)
    cp $W/$kind-$p-*.txt $N/
    f=$(ls $N/$kind-$p-*.txt | sort | sed -n 5p)
    col=2; [ $kind = char ] && col=101
    # line 700 of the fifth file: value in column col increased by 1 mod p
    awk -v c=$col -v p=$p 'NR==700{$c=($c+1)%p} {print}' $f > $f.new && mv $f.new $f
    echo "perturbed $(basename $f) line 700 column $col"
    if [ $kind = traces ]; then sh $S/iib/run.sh $N fit $p; else sh $S/iib/run.sh $N charfit $p; fi ;;
  replay)
    python3 -c "
import json;d=json.load(open('$W/points-$p.json'));d['base'][0][0]=(d['base'][0][0]+1)%$p
open('$N/points-$p.json','w').write(json.dumps(d)+'\n')"
    echo "perturbed constant coefficient of the proposed X"
    sh $S/iib/run.sh $N replay $p ;;
esac
echo "NEGATIVE CONTROL NOT REJECTED"
