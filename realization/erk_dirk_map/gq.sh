#!/bin/bash
# gq.sh PROG ARGS...: run realization/erk_dirk_map/PROG.py on each "NAME[:opt[:opt]]" in turn, from the mirror repo
cd ~/rk_erk_dirk_map/repo
prog=$1; shift
for a in "$@"; do python3 realization/erk_dirk_map/$prog.py ${a//:/ }; done
