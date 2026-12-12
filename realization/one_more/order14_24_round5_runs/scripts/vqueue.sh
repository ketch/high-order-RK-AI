#!/bin/sh
# usage: vqueue.sh STATE CHUNK MAXINDEX   (run pinned via launch.sh). Claims disjoint fibre-index ranges
# [lo, lo+CHUNK) from verify/STATE.next under flock, runs the driver verify on each, output verify/STATE-lo-hi.out.
# Stops when verify/STOP exists, when MAXINDEX is reached, or on any failure (writes verify/FAIL).
. $HOME/rk_o14_round5_runs/env.sh
cd $HOME/rk_o14_round5_runs
st=$1; chunk=$2; max=$3
while [ ! -e verify/STOP ] && [ ! -e verify/FAIL ]; do
  lo=$(flock verify/$st.lock sh -c "n=\$(cat verify/$st.next 2>/dev/null || echo 0); echo \$((n+$chunk)) > verify/$st.next; echo \$n")
  [ "$lo" -ge "$max" ] && break
  hi=$((lo+chunk))
  t0=$(date +%s)
  if sh $D verify $W $st $lo $hi > verify/$st-$lo-$hi.part 2>&1; then
    mv verify/$st-$lo-$hi.part verify/$st-$lo-$hi.out; echo "seconds $(( $(date +%s)-t0 ))" >> verify/$st-$lo-$hi.out
  else
    echo "$st $lo $hi failed $(date -Is)" >> verify/FAIL; break
  fi
done
