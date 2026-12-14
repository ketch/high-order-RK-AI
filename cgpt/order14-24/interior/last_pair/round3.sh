#!/bin/sh
# Called from interior with the parent's one-thread FLINT helpers and scratch area.
set -eu
work=$1
run() { budget=$1; shift; python3 end_checks/limited.py "$budget" python3 -u "$@"; }
run 60 last_pair/a2_round3_macaulay.py 2 2
python3 last_pair/a2_solver_input.py both 65537 outer > "$work/round3-both.ms"
python3 end_checks/limited.py 100 msolve -g 2 -t 1 --random-seed 131 -f "$work/round3-both.ms" -o "$work/round3-both.out"
test "$(tail -n 1 "$work/round3-both.out")" = '[1]:'
echo '[M] eleven-generator outer chart has unit basis at 65537'
run 80 last_pair/a2_round3.py
run 80 last_pair/a2_guarded_fibre.py
run 60 last_pair/a2_rank_circuit.py
run 90 last_pair/a2_quartic_boundary.py
for j in 2 3 4 5; do run 60 last_pair/a2_constant_contact.py "$j"; done
python3 last_pair/a2_solver_input.py mixed 65537 middle > "$work/round3-mixed.ms"
python3 end_checks/limited.py 80 msolve -t 1 --random-seed 131 -f "$work/round3-mixed.ms" -o "$work/round3-mixed.param"
run 80 last_pair/a2_lift.py "$work/round3-mixed.param"
export A2_NORM_LIB="$work/round3-norm.so"
cc -O2 -shared -fPIC $(pkg-config --cflags flint) last_pair/a2_norm.c $(pkg-config --libs flint) -o "$A2_NORM_LIB"
if [ -z "${SECTION_DET:-}" ]; then
    export SECTION_DET="$work/section-det"
    cc -O2 $(pkg-config --cflags flint) last_pair/section_det.c $(pkg-config --libs flint) -o "$SECTION_DET"
fi
run 120 last_pair/a2_global_norm.py
run 75 last_pair/a2_quartic_endpoints.py
run 60 ../bb/round3_components.py
run 90 ../bb/round3_first_pivot.py
run 75 ../bb/round3_scale.py
for state in Ia Ib IIa; do
    run 90 ../bb/round3_fibres.py "$state"
    run 90 ../bb/round3_node_sections.py "$state"
done
for state in Ib IIa; do run 90 ../bb/round3_simple_nodes.py "$state"; done
run 90 ../bb/round3_singular_ia.py
