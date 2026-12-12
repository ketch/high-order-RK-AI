#!/bin/bash
# setup_ws.sh: run on the workstation after code/ and tab/ are copied to ~/rk_chk_cgpt2832_b.
# Makes the negative controls (one entry of order one, in a row with |b_i| of order one, changed by +1e-60) in pert/.
set -e
W=$HOME/rk_chk_cgpt2832_b; cd $W
mkdir -p pert logs
python3 code/make_perturbed.py tab/new_b28w_1.txt pert/new_b28w_1_pert.txt 88 82 1e-60
python3 code/make_perturbed.py tab/new_j31P_94.txt pert/new_j31P_94_pert.txt 82 79 1e-60
python3 code/make_perturbed.py tab/new_Z32s_120.txt pert/new_Z32s_120_pert.txt 104 68 1e-60
python3 code/make_perturbed.py tab/new_Z32s_231.txt pert/new_Z32s_231_pert.txt 106 94 1e-60
