#!/bin/bash
# run10.sh PREFIX WORD K MARKS NAME FIRSTSEED SECONDS CORE...: pop3.jl with FORM=fit on the given cores, all with the same NAME (environment as for pop3.jl)
p=$1 w=$2 K=$3 mk=$4 n=$5 s=$6 l=$7; shift 7; for c in "$@"; do FORM=fit ./jl.sh $c $((l+200)) logs/${p}_$s.log ${POP:-pop3.jl} $w ${OP:-5} $K $mk $s $n $l; s=$((s+1)); done
