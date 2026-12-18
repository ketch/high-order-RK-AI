#!/bin/bash
# ms0.sh FILE..: msolve over Q (characteristic 0): rational parametrization (-P 1) and real roots, 600 s each
for f in "$@"; do echo "=== $f"; timeout 600 ~/rk_msolve/inst/bin/msolve -P 1 -t 1 -f $f -o $f.out; echo "exit $?"; done
