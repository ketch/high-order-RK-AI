#!/bin/sh
set -eu
for task in 0 1 control; do
    python3 end_checks/limited.py 90 python3 -u last_pair/a2_hyper.py "$task"
done
python3 end_checks/limited.py 90 python3 -u ../bb/exceptional_rank.py
for node in D T; do
    python3 end_checks/limited.py 60 python3 -u ../bb/iib_zero.py "$node"
done
for key in '6*a - 5' '2*a - 3'; do
    python3 end_checks/limited.py 90 python3 -u ../bb/exceptional_elim.py "$key"
done
python3 end_checks/limited.py 75 python3 -u ../bb/ordinary_rank.py
python3 end_checks/limited.py 80 python3 -u ../bb/singular_ordinary.py
for test in late_pivots node_collisions opening_lines; do
    python3 end_checks/limited.py 75 python3 -u "../bb/$test.py"
done
for state in Ib IIa; do
    python3 end_checks/limited.py 60 python3 -u ../bb/verticals.py "$state"
    python3 end_checks/limited.py 90 python3 -u ../bb/pencil_lines.py "$state"
done
export BB_GRID="$1/bb-grid.so"
cc -O3 -shared -fPIC $(pkg-config --cflags flint) ../bb/grid.c $(pkg-config --libs flint) -o "$BB_GRID"
python3 end_checks/limited.py 160 python3 -u ../bb/quadratic.py prepare "$1/quadratic.json"
python3 end_checks/limited.py 100 python3 -u ../bb/quadratic.py 0 "$1/quadratic.json"
for pivot in 1 2 3; do
    python3 end_checks/limited.py 120 python3 -u ../bb/quadratic.py "$pivot"
done
sh last_pair/flags.sh "$1"
