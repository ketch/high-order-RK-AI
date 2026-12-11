#!/bin/bash
# usage: cal.sh s p [opts...] -> msolve -g 1 (leading ideal of the grevlex GB) on the system, with a 2.8 GB / 590 s cap
s=$1; p=$2; shift 2
tag=$(echo "$@" | tr ' ' '_')
f=sys_s${s}_p${p}${tag:+_$tag}.ms
python3 gen_ms.py $s $p "$@" >| $f || exit 1
python3 run_capped.py 2800 590 msolve -g 1 -f $f -o out_${f%.ms}.txt
echo "s=$s p=$p $*: $(tail -c 120 out_${f%.ms}.txt | tr '\n' ' ')"
