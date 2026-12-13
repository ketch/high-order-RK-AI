# What we learned from github.com/Shonanu/rk79-structure (2026-12-13)

These results are **not ours**. They come from the public repository
[Shonanu/rk79-structure](https://github.com/Shonanu/rk79-structure) (commit ef605e6a, 2026-12-13; author signs as
Mo Qing; Zenodo DOI 10.5281/zenodo.25160936; Apache-2.0 license). The repository says that ChatGPT proposed the proof
and wrote the Lean code, that Claude audited it, and that no human expert has checked it. This folder records what we
learned from it and the little we checked ourselves. Labels: [Q] quoted from the repository, [X] exact check here,
[N] numerical check here.

## Results in the repository that were new to us

1. **D(1) at (7,9)** [Q, Lean]: every explicit 9-stage method of order 7 (over any field of characteristic 0)
   satisfies D(1): sum_i b_i a_ij = b_j (1 - c_j) for all j. The proof rests on a rank theorem: for any explicit
   method of order 7, with any number of stages, the stage vectors psi(T) of the rooted trees with at most 6 vertices
   span a space of dimension at least 9. Before this we had D(1) at (7,9) only numerically (FINDINGS 18); our
   caterpillar count does not force it there (`realization/cat10_theory/NOTES.md` Section 7). Lean 4 (v4.37.0-rc2), 22 modules; the repository's logs report
   kernel checks (leanchecker, nanoda) and the axioms propext, Classical.choice, Quot.sound. **We have not built the
   Lean project.** A reviewing agent read the main statements and the definitions of psi, gamma, |T| and strict lower
   triangularity and found them standard, with no `sorry`, `axiom` or `native_decide` in the sources.
2. **Exact rational (7,9) methods with b_2 != 0** (`examples/tableaux.json`, named F4, F5, F6 there), on 4-parameter
   families constructed by hand in the repository's report (construction [Q]). Every (7,9) method we knew had
   b_2 = 0 (Khashin's two printed examples, and all 21 converged points of our free searches, |b_2| <= 5.5e-4) [N].

## Our checks

- `code/conv.py` converts `examples/tableaux.json` to the a/b layout (exact rationals) and checks c = A1, D(1) and
  the zeros of y = Ac - c^2/2 (`logs/conv.log`): b_2 = -2368/132965, -2974116605/105381998568, 8991/45046; c_9 = 1;
  D(1) holds exactly; y vanishes exactly at stages {1,4,9}, {1,5,9}, {1,6,9} [X].
- `realization/checks/tools/spancheck/spancheck.py` at P = 7 and 8 (`logs/spancheck.log`): all three satisfy every
  rooted-tree condition through order 7 over Q, and fail at order 8 [X].
- The reviewing agent also found (own scripts, not kept): the Jacobian of the 85 order conditions in the 45
  entries has rank 41 at each example (tangent dimension 4) [X]; F6 is the reflection of F4 [X]; the dimension bound
  of item 1 holds at all 143 of our (7,10) and 23 of our (7,9) numerical points [N].

Reproduce: clone the repository, then
`python3 -I code/conv.py <clone>/examples/tableaux.json <outdir>` and `spancheck.py <outdir>/F4_example.txt 7`.

## Already known (not new)

Order 7 needs 9 stages (Butcher 1965); c_9 = 1 at (7,9) (FINDINGS 27, a stronger statement); b_9 != 0 and
c_2 != 0 (Butcher 1965, Lemmas 4 and 5); the 6-dimensional (7,9) family with b_2 = 0 (Khashin's preprint);
c_4 = 1 at (4,4) and c_7 = 1 at (6,7) (Butcher 1965, Lemmas 9 and 12).

## Possible follow-up (not started)

The same mechanism at order 8: if the trees with at most 7 vertices span a space of dimension at least 11 for every
explicit order-8 method, D(1) follows at (8,11). Numerically this dimension is 11 at all 92 of our (8,11) points [N].
This bears on the D(1) conjecture only, not on stage counts.
