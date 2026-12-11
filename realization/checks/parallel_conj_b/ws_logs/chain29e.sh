#!/bin/bash
J="$HOME/.juliaup/bin/julia -t1 --project=jlenv"
while kill -0 1732056 2>/dev/null; do sleep 20; done
while kill -0 1845387 2>/dev/null; do sleep 20; done
$J xspec.jl 2 out/f64_1e-3/end_ctl_k0.txt out/x2_1e-6_k0.txt.z out/x2_from_note_ctlp_k0.txt.z out/x2_1e-5_k0.txt.z
echo ALLDONE
