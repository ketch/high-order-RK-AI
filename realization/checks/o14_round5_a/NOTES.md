# Notes: check A of ChatGPT's round five (order 14, 24 stages, I-alpha / II-beta)

Verdicts and details: CHECK.md. Code in code/ (Julia/Nemo on the workstation via code/wsrun.sh; Python placecheck on
the laptop). Workstation folder ~/rk_chk_o14r5_a (env/ is a copy of a Nemo 0.51 environment).

Reproduce: julia --project=env code/derive.jl data/C_iajson.txt out; code/factorH.jl data; code/fibres.jl data enum LO HI;
code/subres.jl data; ONLY_SUPPORT=1 code/fibre_algebra.jl data; python3 code/placecheck_py.py ws/C_iajson.txt ws/identity.txt
src/bb/round5/ia-eliminant.txt 522782 roots.

Completed: identity on 1,336 own fibres (24,048 zeros > 20,898), negative control, exact support identity over Q[D]/F.
Open (not needed): six-orbit Julia placecheck.
