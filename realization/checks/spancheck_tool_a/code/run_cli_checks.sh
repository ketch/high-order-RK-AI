#!/bin/bash
# Check A: command-line cases (exit codes, parsing, number fields, towers). Run from realization/checks/spancheck_tool_a.
SC=../tools/spancheck/spancheck.py
T=../tools/spancheck/tests/inputs
run() { echo "== $*"; python3 $SC "$@" 2>&1 | grep -v '^time' | cut -c1-260; echo "exit ${PIPESTATUS[0]}"; }
run $T/rk4.txt 4
run $T/rk4.txt 5
run inputs/does_not_exist.txt 4
run $T/rk4.txt 4 --perturb 99 1 1
run $T/rk4.txt 4 --perturb 0 1 1
run $T/rk4.txt 4 --root-mod
run $T/rk4.txt 4 1000003 --root-mod 5
for f in parse1 nf_nonmonic_reduce nf_nonsqfree nf_nonsqfree_r1 nf_nonsqfree_noroot nf_root_endpoint_ok \
         nf_root_endpoint_root nf_root_two nf_field_after nf_deg0 bad_index0 bad_twovals bad_dup bad_cline \
         nf_approx_midpoint tower_gauss2_field tower_gauss2_zd tower_nonfield_nozd; do
  run inputs/$f.txt 2
done
run inputs/tower_gauss2_field.txt 4
run inputs/tower_gauss2_field.txt 5
run inputs/tower_nonfield_nozd.txt 5
run inputs/tower_gauss2_zd.txt 5 auto
run inputs/nf_approx_midpoint.txt 1
