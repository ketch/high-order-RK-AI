#!/bin/bash
# queue.sh CORE FILE: run the lines of FILE (arguments of run.sh after CORE) one after another
core=$1; file=$2
cd ~/rk_chk_seff7_b
while read -r line; do
  [ -z "$line" ] && continue
  echo "$(date +%FT%T) start $line"
  bash run.sh $core $line
  echo "$(date +%FT%T) end $line rc=$?"
done < "$file"
