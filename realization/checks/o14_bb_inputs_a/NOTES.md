# Notes: check A of the quoted B-B inputs (order 14, 24 stages)

Verdicts, arguments and reproduction are in `CHECK.md`; this file lists the results and the files.

## Results

- Item 1 (bb/README guards, witnesses, Section 9 rank and invertibility, first pivot): correct as used by rounds 5
  and 6 [P, X, M, Q]. Algebra of Section 9 re-derived and checked symbolically; RK-structure inputs of Section 9
  quoted. Generic rank four, unit det H and unit tau at all 54 points of four exact fibres per source [X]. All
  ChatGPT bb scripts for I-beta / II-alpha rerun with identical output [X rerun]; own modular check of the factor
  list of Res_c(P, Q) [M]. First-pivot proof: not an input of FINDINGS 213, 229, 230; scripts rerun only.
  Remark: the pure-direction argument should use rows 4, 5, 6 (not 3, 4, 5); conclusion unchanged.
- Item 2: deg(a, D, c) = (54, 90, 72) for I-beta and II-alpha [X for a, D (C irreducible); M own and X rerun for c];
  (18, 36, 18) for I-alpha (own method as positive control [M]; exact in o14_round5_a).
- Item 3: exact.cpp accepts a fibre only if C(a0, .) has full degree 54 and is squarefree, every denominator is a
  unit at all 54 points (FLINT's check detects zero divisors [X]) and tau U = H C_D holds in Q[D]/C(a0, D) [P];
  distinct indices give distinct reduced fractions [X]. Corrupted identities abort (both sources, three
  corruptions each) [X]; the verifier's tau equals an independent exact tau on 4 fibres per source [X]; the eight
  skipped fractions of the full runs are all non-squarefree fibres [X]; late ranges re-verified [X].

## Files

- `code/`: `hand_checks.py` (laptop), `enum_check.py` (laptop), `test_nf_inv.c`, `exact_dump.cpp`, `corrupt.py`,
  `tau_julia.jl` (needs checker B's `src6.jl`, `core.jl`, `iibtest.jl` from `../cgpt_o14_round6_b/code/`),
  `compare_tau.py`, `skip_reasons.py`, `item2_degrees.jl`, `vertical_factors.jl`, drivers `ws_item1.sh`,
  `ws_item3.sh`.
- `logs/`: laptop logs, `compare_item1_reruns.txt`; `logs/ws/`: workstation logs (home paths replaced by `~`).
- `data/julia_tau_{Ib,IIa}.txt.gz`: the independent exact tau on the four fibres (regenerable in about 20 minutes;
  optional to commit).

## Open

Nothing within the scope beyond what CHECK.md Section 6, remark 4 lists as quoted.
