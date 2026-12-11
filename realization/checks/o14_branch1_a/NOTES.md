# Notes for check A of branch 1 (order 14 with 24 stages)

Results, labels and verdict: `CHECK.md`. This file says how to reproduce them.

## Inputs (copied, unchanged, from the author's workstation folder; md5 checked for the small ones)
`b1_Ip_redGB.txt` (Gr, 262 MB), `b1_Ip_dehom.txt` (S0, 1.09 GB), `b1_homog_Ip_GB_mine3.txt` (G, 1.09 GB,
copied as `G_homog_Q.txt`), `R1_Q.txt`, `b1_e.txt`, `lcD.txt`, `b1_polys.txt`, `b1_gbmodp_worker.sing`,
`b1_gb_verify3.sing`. The large files are not in the repository; they are on the workstation in the
author's folder `rk_o14branches/` and in the checker's folder `rk_chk_o14b1_a/`.

## Reproduction (workstation, one core each, 32 GB cap; times from the logs)
```
python3 mkinputs.py                       # W.txt, D.txt, E.txt, e_sing.txt for Singular
julia --project=ENV run.jl setup          # 26 s: O (510), border (126), M_Y, M_c, M_b -> struct.jls
julia --project=ENV run.jl commute        # 210 s: exact commutation
julia --project=ENV run.jl gens           # 357 s: phi(W), phi(D), phi(E), phi(R1), phi(Gr_i) = 0
julia --project=ENV run.jl cert me 2 6    # 148 s: phi(e^2 m^6) = 0 (m first)
julia --project=ENV run.jl cert em 2 6    # 190 s: same, e first
julia --project=ENV run.jl cert me 2 5    # 144 s: control e^2 m^5 (nonzero)
julia --project=ENV run.jl pert 2 6       # 151 s: control (e+1)^2 m^6 (nonzero)
julia --project=ENV cmp_orders.jl         # phi(e^2 m^5) equal in both orders; phi(e m^6) nonzero
julia --project=ENV run.jl s0lm           # 27 s: LM(S0), minimal generators = LM(Gr), colength 510
julia --project=ENV run.jl s0 range A:B   # phi(S0_i) for i in A..B (four ranges, about 1 h each)
julia --project=ENV resultant_check.jl    # 20 s: Res_X(D_Y(X), Delta) = R1
echo 2147483543 > prime.txt
Singular -q p3_modp.sing                  # 4 min: Krull dim / multiplicity of homog(F) mod q; controls mod q
Singular -q fresh_modq.sing               # 14 s: reduced bases of homog(F) and of F mod q
python3 compare_modq.py 2147483543 G_homog_Q.txt Gq_homog.txt Ycbh
python3 compare_modq.py 2147483543 b1_Ip_redGB.txt Gq_dehom.txt Ycb
julia --project=ENV gb_groebnerjl.jl 1073729477 2147483543   # Groebner.jl leading monomials
Singular -q issb_test.sing                # std recomputes on input marked isSB
python3 chain_checks.py                   # generator texts, W/D/E identity, R1 integral
```
ENV = a Julia environment with AbstractAlgebra and Groebner (a copy of an existing project environment
was used; `bbcert.jl`/`run.jl` need only Base and Serialization). `launch.sh` / `launch_sing.sh` are the
wrappers used (taskset, `systemd-run --user --scope -p MemoryMax=32G -p MemorySwapMax=0`, nohup setsid).
Singular 4.4.1 (the project's build), Julia 1.10.14, python3 with integers only.
`p3_modp.sing` ran in an earlier version that wrote its leading-monomial file under a name containing a
newline (read from `prime.txt`); the file was renamed to `lm_2147483543.txt` by hand and the script
fixed (`Ps = string(P)`); nothing else changed. In `logs/s0_*_stopped.log` are two partial S0 runs that
were stopped by their PIDs to split the work over four cores (no failures in them).

## What is open
* An exact proof of G in J (equivalently S0 in I') that does not rely on the author's Singular runs
  (std over Q on G, 29.4 h). See CHECK.md (b) 4 for why the cheap mod-p Hilbert-function route fails.
* Not part of this check: the derivation of the branch-1 system, the nonvanishing of m at admissible
  points, and the exclusion of the seven orbits (item 5 of the author's notes).
