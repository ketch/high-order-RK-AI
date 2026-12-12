#!/bin/bash
# setup_ws.sh: run on the workstation from ~/rk_chk_cgpt3334_b after the code/ and tab/ files are copied there.
# Makes the negative controls (one entry + 1e-60) in pert/.
set -e
W=$HOME/rk_chk_cgpt3334_b; cd $W
mkdir -p pert logs
python3 code/make_perturbed.py tab/new_A33t_1.txt pert/new_A33t_1_pert.txt 100 75 1e-60
python3 code/make_perturbed.py tab/new_A33t_2.txt pert/new_A33t_2_pert.txt 100 75 1e-60
python3 code/make_perturbed.py tab/new_A33u_1.txt pert/new_A33u_1_pert.txt 101 71 1e-60
python3 code/make_perturbed.py tab/new_B34a_1.txt pert/new_B34a_1_pert.txt 94 77 1e-60
python3 code/make_perturbed.py tab/new_B34a_59.txt pert/new_B34a_59_pert.txt 99 77 1e-60
