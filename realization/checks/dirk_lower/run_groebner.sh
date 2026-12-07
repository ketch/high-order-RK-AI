#!/bin/bash
# Runs Singular (path in $SINGULAR) on all inputs tmp/*.sing given as arguments, 4 at a time on cores 56-59, 16 GB each.
ulimit -v 16777216; export OMP_NUM_THREADS=1; mkdir -p log
i=0; for f in "$@"; do echo "$f"; done | xargs -P 4 -I{} --process-slot-var=SLOT bash -c 'f={}; taskset -c $((56+SLOT)) timeout 7200 "$SINGULAR" -q "$f" < /dev/null > log/$(basename "$f" .sing).log 2>&1; echo "$(basename $f) exit $?" >> log/status.txt'
echo finished >> log/status.txt
