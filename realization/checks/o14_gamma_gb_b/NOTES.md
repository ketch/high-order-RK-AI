# CHECK B, gamma Gb: how it was done and how to reproduce it

Date: 2026-12-13. Verdicts: `CHECK.md`. Labels as there ([P], [X], [M], [Q], [R]).

## Method

Independent derivation from the definitions in `realization/one_more/order14_proof5/NOTES.md` (N5) Sections 1, 5, 6,
Lemmas 1, 2 of `realization/one_more/order14_proof3/NOTES.md` (N3), and the test statements in
`realization/one_more/order14_gamma_p4/NOTES.md` Section 1. ChatGPT's files (`cgpt/order14-24/bb/gb/`) were read but
not imported or run.

1. `code/step1.sing` (Singular, over Q). Builds q, m, g = J^2 q, b = mq, Jq in a ring with t, checks
   Jb = mJq - m'g + 2Jg, and forms the coefficient matrices directly. (a) p = 0: all 5x5 minors of the seven rows
   g, tg, Jg, mJq, b, tb, Jb on powers 2..7, saturated by the guards: (1) [X]; controls: also (1) with only k(k-1)
   saturated; nonempty without saturation. (b) p != 0: 5x5 minors of g, tg, Jg, mJq, tb, saturated by
   p k(k-1)(cubic): contains dp - P and ds - S, and equals the ideal of the curve (p, s) = (P/d, S/d) off d = 0
   (both inclusions); 1 in (d, P). Also run without the cubic guard (relations still hold).
2. `code/step2b.sing` (Singular, over Q). Rows g, tg, Jg, d mJq, d b with m replaced by d t^2 - S t + P (justified by
   step 1), and K(ct)/c on powers 1..7; the 7 six-row minors in Q[c,k], saturated by P d k(k-1)(cubic): zero-
   dimensional, vdim 66; elimination of c gives one polynomial R of degree 66 (`logs/step2b_elim.txt`). 16 s, 18 MB.
   (Check: the step-1 minors vanish identically after the substitution.)
3. `code/irred.py`, `code/irred.sing`: irreducibility of R by factorization patterns modulo 1009, 1013, 1019, and by
   Singular `factorize`. `code/gbplace.py` also factors R with FLINT.
4. `code/gbplace.py` with `code/gblib.py` (python-flint, finite fields F_{l^e} via `fq_default_ctx`): at the place
   (l, k0): roots of R mod l, simplicity, guards, s and p mod l, the seven minors as polynomials in c (expansion along
   the K row: the coefficient of c^j is K_{j+1} times a 5x5 minor), their degrees and gcd, physical coordinates
   f(t/c), ranks of U and of the U_7 generators, U' as the kernel of the pairing matrix B(f, t^j), then testA, testB
   (quadratic by interpolation at y = 0, 1, 2 and checked at 3, 4, 5; roots in F_{l^2}; left kernel at each root),
   testP (all six roots of K/t in F_{l^D}, D = lcm(2, degrees of the factors of K/t)). Run at l = 1000039 (the
   certificate's place) and at the two further places of N5.
5. `code/controls.py`: planted/random planes for testA and testP; genuine type-B halves for testB (halves built by
   `realization/checks/order14_lower_closed/halves.py`, whose output `tmp/halves_*.json` lies on the workstation in
   the folder of that check; `halves.py` is imported only to compute U_6(12) of each half from its tableau).

`code/step2.sing` is a second elimination that does not use the formulas for s, p at all (minors of claim 2 and of
the K condition together in Q[s,p,c,k], saturation by p and the guards, elimination of s, p, c); `code/step2a.sing`
is the same with the step-1 ideal saturated first. Both **did not finish**: they were stopped in the saturation step
after 16 and 6 minutes (under 100 MB). They are redundant, because step 1 proves that the p != 0 ideal equals the
curve ideal used in step 2b.

## Results (all logs in `logs/`)

- `step1.log`: identity true; p = 0 ideal (1); p != 0 ideal = curve ideal; dp - P, ds - S members; gcd(d, P) = 1.
- `step2b.log`, `step2b_elim.txt`: vdim 66, eliminant of degree 66.
- `irred_py.log`, `irred_sing.log`: R irreducible over Q.
- `gbplace.log`: at l = 1000039: 794614 the only root of R in F_l, simple; c = 228351 forced; ranks 2, 5, pairing 4,
  dim U' = 2; testA rank 4 (fails); Q(y) = 768207y^2 + 463124y + 623229 (= ChatGPT's quadratic mod l), roots in
  F_{l^2}, at both roots kernel a line, independent branch, rank 5 (fails); testP rank 3 at all six roots (fails).
  Same verdicts at l = 1000081, 1000099 (with c = 723506, 684114 as in N5).
- `controls.log`: testA 50/50 planted, 0/50 random; testP 10/10 planted, 0/10 random; testB fits for 2849 of 2877
  genuine type-B halves, EXAMINE at one root for the other 28 (as in the P4 note).

## Reproduce

Workstation, in a work folder containing the files of `code/` (Singular 4.4.1 and a Python 3.12 with python-flint
0.9.0 and sympy; on the workstation they are in the environment of `rk_o14proof5/env.sh`):

    Singular -q --no-rc step1.sing  > step1.log
    Singular -q --no-rc step2b.sing > step2b.log          # writes step2b_elim.txt
    Singular -q --no-rc irred.sing  > irred_sing.log
    python3 irred.py step2b_elim.txt > irred_py.log
    python3 gbplace.py step2b_elim.txt 1000039 794614 1000081 849272 1000099 420799 > gbplace.log
    python3 controls.py HALVESDIR > controls.log          # HALVESDIR: halves.py + tmp/halves_*.json

Each run takes under 30 s and well under 1 GB, except step2.sing (see above). `code/launch_sing.sh NAME CPU MEMKB`
starts NAME.sing detached on the workstation.

## Open

Nothing for this certificate. The quoted inputs (the Gb family and its guards, dim U_7 = 5, the cut statements, the
list of right ends and the necessity of the three tests) are outside this check.
