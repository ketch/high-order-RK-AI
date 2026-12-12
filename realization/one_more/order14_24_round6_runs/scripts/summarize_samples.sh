#!/bin/sh
# usage: summarize_samples.sh MODE PRIME   (MODE traces or char)
# Lines and accepted/skipped counts over all sample files of one prime; per-job wall time, peak RSS, exit status.
R=$HOME/rk_o14_round6_iib; . $R/env.sh
m=$1; p=$2
ls $W/$m-$p-*.part 2>/dev/null && echo "UNFINISHED PARTS"
echo "files $(ls $W/$m-$p-*.txt | wc -l) lines $(cat $W/$m-$p-*.txt | wc -l)"
cat $W/$m-$p-*.log | awk '/^accepted/{a+=$2;t+=$4} /^skip/{s[$3]++} END{print "accepted",a,"cpu_s",t; for(k in s)print "skip reason",k,s[k]}'
[ $m = traces ] && pre=sample || pre=char
for f in $R/logs/$pre-$p-*.log; do
  awk '/Elapsed/{e=$NF} /Maximum resident/{r=$NF} /Exit status/{x=$NF} END{print e, r, x}' $f
done | awk '{if($2>r)r=$2; if($3!=0)bad++; print "job wall",$1} END{print "max_rss_kB",r,"nonzero_exits",bad+0}' | sort | uniq -c | sort -k3 | tail -4
