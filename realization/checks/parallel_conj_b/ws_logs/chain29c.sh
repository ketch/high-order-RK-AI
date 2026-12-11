#!/bin/bash
J="$HOME/.juliaup/bin/julia -t1 --project=jlenv"
while kill -0 1724888 2>/dev/null; do sleep 20; done
# float64 endpoint of the 1e-3 control (k0, 1.79e-11) written by the note, Float64x2 LM with a wide damping range
XLAYOUT=1 MU0=1e-16 MUDEC=10 $J lm.jl xlm ctl 2 out/note_ctlp_q0.001_k0_x.txt 40 out/x2_from_note_ctlp_k0.txt 2400
# my float64 endpoint of the 1e-3 start, same settings
MU0=1e-16 MUDEC=10 $J lm.jl xlm ctl 2 out/f64_1e-3/end_ctl_k0.txt 40 out/x2b_from_f64end_1e-3_k0.txt 2400
# crossover: start at 1e-6, float64 and Float64x2 with the same (polishing) settings
MU0=1e-16 MUDEC=10 $J lm.jl ctl 1e-6 0 1 300 out/f64pol_1e-6
MU0=1e-16 MUDEC=10 $J lm.jl xlm ctl 2 out/st_1e-6/start_ctl_k0.txt 60 out/x2_1e-6_k0.txt 2400
echo ALLDONE
