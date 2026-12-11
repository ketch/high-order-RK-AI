#!/bin/bash
# tq.sh ARGS...: run tangent.py on each "NAME[:keepO]" in turn, from the mirror repo
cd ~/rk_erk_dirk_map/repo
for a in "$@"; do python3 realization/erk_dirk_map/tangent.py ${a/:/ }; done
