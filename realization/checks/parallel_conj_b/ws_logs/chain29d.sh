#!/bin/bash
J="$HOME/.juliaup/bin/julia -t1 --project=jlenv"
while kill -0 1732056 2>/dev/null; do sleep 20; done
XLAYOUT=1 MU0=1e-16 MUDEC=10 $J lm.jl xlm ctl 2 out/note_ctlp_q0.001_k0_x.txt 40 out/x2_from_note_ctlp_k0.txt 2400
echo ALLDONE
