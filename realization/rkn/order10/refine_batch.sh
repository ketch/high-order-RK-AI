#!/bin/bash
# usage: refine_batch.sh p s file1 [file2 ...]  -> methods/<name>.txt, one log line block per file
p=$1; s=$2; shift 2
for f in "$@"; do
  b=$(basename $f .txt); b=${b#raw_}
  echo "=== $f"
  ~/.juliaup/bin/julia --project=$HOME/rk_julia/jlenv_ns refine_bf.jl progs/exact_full_$p.txt $p $s $f methods/ref_$b.txt 512 60
done
