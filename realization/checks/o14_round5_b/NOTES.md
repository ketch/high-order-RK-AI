# Notes: check B of round 5 (I-alpha / II-beta, order 14 with 24 stages)

Verdicts and details are in `CHECK.md`. Summary:

- [X] Moment form of the local scalar identity, the I-alpha source curve C(D,T) (bidegree (36,18),
  irreducible over Q, equal to ChatGPT's), and irreducibility of the degree-422 eliminant F over Q.
- [M] At p1 = 998,244,353 and p2 = 2,013,265,921 an independently computed eliminant (norm of the reflected
  trace over the fibre algebras, rational reconstruction) has numerator
  F · D^12 (D-1)^10 (2D^2+3D+2)^2 (sextic)^2 (3D^2-3D-2)^2; F matches ChatGPT's file; every trace zero
  off F, and every singular point of C, violates a guard or has nonzero trace.
- [M] Every root of F: unique source point, one scalar-compatible assignment, both assignments fail the
  II-beta opening (own test and ChatGPT's r, q). Deletion control passes.
- Not checked: the characteristic-zero steps (ChatGPT's exact identity tau U = H C_T and its lifting
  argument).

## Reproduce

Workstation, Julia 1.10 with Nemo 0.57 (environment copied from an existing project environment), one
thread, 32 GB cap (`code/launch.sh CORE NAME cmd...`):

```sh
julia --project=env code/curve.jl 0 curve_QQ.txt code/ia_strings.txt          # exact curve
julia --project=env code/curve.jl 998244353 curve_998244353.txt code/ia_strings.txt
julia --project=env code/sample.jl 998244353 curve_998244353.txt 16000 11 sampA.txt   # and seed 22
julia --project=env code/recon.jl 998244353 ia-eliminant.txt 500 sampA.txt sampB.txt
julia --project=env code/extra.jl 998244353 recon_num_998244353.txt ia-eliminant.txt cofactor_998244353.txt
julia --project=env code/roots.jl 998244353 curve_998244353.txt ia-eliminant.txt elim
julia --project=env code/roots.jl 998244353 curve_998244353.txt cofactor_998244353.txt elim
julia --project=env code/roots.jl 998244353 curve_998244353.txt ia-eliminant.txt sing
sh code/chain_p2.sh 2013265921                                                  # second prime
```

Laptop: `python3 code/derive.py`, `python3 code/iib_rq_derive.py`,
`cc -O2 code/irred.c -lflint -lgmp -o irred && ./irred ia-eliminant.txt 60 1100000000 [full]`.
Total compute about 1 core-hour; peak resident memory about 0.7 GB.

## Open

The six remaining B–B pairs (CHECK.md Section 5). The same norm-plus-reconstruction method could give the
complete modular trace eliminants of the I-beta and II-alpha sources [H].
