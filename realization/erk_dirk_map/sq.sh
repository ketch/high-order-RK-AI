#!/bin/bash
# sq.sh ARGS...: run second.py on each "NAME[:keepO]" in turn, from the mirror repo
cd ~/rk_erk_dirk_map/repo
for a in "$@"; do python3 realization/erk_dirk_map/second.py ${a/:/ }; done
