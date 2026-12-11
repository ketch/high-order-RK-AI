#!/bin/bash
# runsing.sh: run every sing/*.sing that has no .out yet, one after the other
for f in "$@"; do timeout 3600 ~/rk_proofcheck/sing/bin/Singular -q $f > ${f%.sing}.out 2>&1; done
