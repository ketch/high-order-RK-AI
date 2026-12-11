#!/bin/bash
# hpvar.sh JSONL LINE TAG: fp6hp.jl with several rank cuts / damping; stops at the first that writes the json
f=$1; l=$2; t=$3; JL="$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns"
for opt in "HPTOL=1e-9" "HPTOL=1e-8" "HPTOL=1e-7" "HPTOL=1e-6" "LMD=1e-8" "LMD=1e-6" "HPTOL=1e-5"; do
  o=${opt/=/_}; rm -f data/${t}_$o.json
  env $opt timeout 900 $JL fp6hp.jl $f $l data/${t}_$o.json > logs/${t}.hp_$o.log 2>&1
  echo "$opt: exit $? $(grep -c . data/${t}_$o.json 2>/dev/null) lines; $(grep -E "^it" logs/${t}.hp_$o.log | tail -n 1)"
  [ -s data/${t}_$o.json ] && break
done
