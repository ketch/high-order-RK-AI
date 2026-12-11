#!/bin/bash
# usage: cal2.sh s p [opts...] -> beta-eliminated system (gen_elim.py), msolve -g 1, cap 2.8 GB RSS / 590 s
s=$1; p=$2; shift 2
tag=$(echo "$@" | tr ' ' '_')
f=elim_s${s}_p${p}${tag:+_$tag}.ms
python3 gen_elim.py $s $p "$@" >| $f 2>| ${f%.ms}.genlog || exit 1
tail -1 ${f%.ms}.genlog
python3 run_capped.py 2800 590 msolve -g 1 -f $f -o out_${f%.ms}.txt
echo "s=$s p=$p $*: $(tail -c 120 out_${f%.ms}.txt | tr '\n' ' ')"
