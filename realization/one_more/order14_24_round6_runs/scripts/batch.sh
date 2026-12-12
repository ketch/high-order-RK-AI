#!/bin/sh
# usage: batch.sh MODE LO HI PRIME FIRSTCORE NCORES
# MODE is sample or char (iib/run.sh). Splits [LO, HI) into NCORES disjoint ranges, one job per core
# FIRSTCORE .. FIRSTCORE+NCORES-1, each through launch.sh. Output files: work/{traces,char}-PRIME-lo-hi.txt.
R=$HOME/rk_o14_round6_iib
mode=$1; lo=$2; hi=$3; p=$4; c0=$5; nc=$6
n=$((hi-lo)); i=0
while [ $i -lt $nc ]; do
  a=$((lo + n*i/nc)); b=$((lo + n*(i+1)/nc))
  sh $R/launch.sh $((c0+i)) $mode-$p-$a-$b "sh \$S/iib/run.sh \$W $mode $a $b $p"
  i=$((i+1))
done
