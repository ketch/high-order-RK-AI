# Check B of `realization/rkn/order7/NOTES.md` (S_RKN(7): six stages for order 7)

2026-12-11, independent checker B (reports to the realization supervisor). I did not coordinate with checker A.
I did not edit `realization/rkn/order7/`. Everything here was written for this check: `genb.py`, `controls.py`,
`cmpb.py`, `certcheck_b.py`, `handcheck_b.py`, `runms_b.sh`; logs in `logs/`, my msolve inputs in `ms/`.

**Labels.** [P] re-derived by hand here; [X] exact computation over Q; [M] modulo a prime; [N] numerical;
[Q] quoted (location given); [H] hypothesis.

**Notation** (as in `realization/rkn/NOTES.md` Section 0 and the note's header). A 6-stage explicit RKN method is
(A, c, d, b): A = abar strictly lower triangular, C = diag(c), d = y' weights, b = y weights. Words w in A (degree 2)
and C (degree 1); Q_w = w(J^2, t)1, <f> = int_0^1 f. v = A1 - c^2/2, u = Ac - c^3/6, rho_m = d C^m A - d p_m(C) with
p_m = (J*)^2 t^m, J* f = int_t^1 f. E_l, F_l, Ehat_k, Fhat_k, d_l = dim F_l, dh_k = dim Fhat_k as in NOTES Section 3.1.
START: c_1 = 0. END: c_6 = 1 and b_6 = 0. K_x: reproducing kernel of P_3 at x for <.,.>; R1, R0: roots of K_1, K_0.
"[1]" = reduced Groebner basis {1}.

## Verdict: **holds**

No mathematical error found. Every claim I checked holds as stated, with its label. Two remarks on wording, neither of which
changes a result (Section 6). The statement "S_RKN(7) = 7" is still **not** proved: the note says so correctly (the
branch "neither", systems F_i6, has only [M] evidence).

## 1. Own derivation of the reduction (done before checking Section 4 against it) [P]

I re-derived the structure from the word conditions of linear problems, d w 1 = <Q_w> (deg w <= 6) and
b w 1 = <(1-t) Q_w> (deg w <= 5), and the cut/pairing framework of NOTES Section 3.1 (Fhat_k orthogonal to E_l for
k + l <= 6; dim E_l = l + 1 + d_l for 2l <= 6). I had read the note's statements before this step; the arguments below
are my own reconstruction, and they agree with the note's Section 2 step by step.

- **Minimality.** Theorem 2 gives n >= 6, so a (7,6) method is minimal; hence d_6 != 0 once b = d(I-C) (otherwise
  b_6 = 0 and stage 6 can be deleted), and END is equivalent to c_6 = 1.
- **b = d(I-C) always.** Lemma 1 for j = 1: columns, F_1 = 0 != F_3 (d c = 1/2 and N = 6 (C^+)^2 A nilpotent); rows,
  with z = d(I-C), zA - z(I-C)^2/6 = rho_0 - rho_1 (using p_0 - p_1 = (1-t)^3/6 [X]), then z is in Fhat_1 = Fhat_3 by the
  nilpotent-series argument, contradicting z 1 = 1/2. Cut (I) at k = l = 3: 6 >= 4 + d_3 + dh_3 >= 4 + 1 + (dh_1 + 1),
  so dh_1 = 0, i.e. bhat = b - d(I-C) = 0, and d_3 = dh_3 = 1.
- **START and END** is impossible: e_6 is orthogonal to Fhat_3 and not in E_3 (P(0) = (e_6)_1 = 0 kills the multiple of the
  orthogonal polynomial of degree 3 for weight 1-t), so 6 >= 5 + 1 + 1.
- **END only** (c_6 = 1, c_1 != 0): F_2 = F_3 = span{v}; cut (I) at l = 2, k = 4 with e_6 (e_6 not in E_2) gives
  dh_4 <= 1, so dh_2 = 0 (Lemma 1), rho_0 = 0, Fhat_3 = Fhat_4 = span{rho_1}, rho_1 C = mu rho_1 and entry sum 0: a
  repeated node. This is system E_ij (15 systems).
- **Neither:** F_2 = F_3 = span{v}, Fhat_2 = Fhat_3 = span{rho_0}; v_1 = -c_1^2/2 and (rho_0)_6 = -d_6(1-c_6)^2/2 are
  nonzero, which gives FF ((c_k - c_1) v_k = 0, u = (c_1/3) v) and ROWS ((c_j - c_6)(rho_0)_j = 0,
  (1-c_6)^2 rho_1 = 2 p_1(c_6) rho_0), and c_i = c_6 for some i < 6. System F_i6 (5 systems).
- **START only** (c_1 = 0, c_6 != 1): ROWS and c_i = c_6 as above; cut (II) at k = 2, l = 4 with e_1^T gives d_4 <= 1,
  so d_2 = 0 (A1 = c^2/2) and F_3 = F_4 = span{u}; c_2 = 0 would make stages 1 and 2 identical (a_21 = c_2^2/2 = 0) and
  give a 5-stage method of order 7, so c_2 != 0, u_2 = -c_2^3/6 != 0, TF holds. System T_i6 (5 systems).
- Run of the author's `equality_cases.py 7 6` (read only): branch dimension vectors as stated in Section 2(c) of the note
  [X]: neither d, dh = 0 0 1 1 2 ...; END only dh = 0 0 0 1 1 ...; START only d = 0 0 0 1 1 ...; START and END: none.
- The note's remark on G_i6 (Section 2, "About G_i6") is right: G_46, G_56 empty would replace F_46, T_46, F_56, T_56.

Conclusion: the reduction to the 25 systems E_ij, F_i6, T_i6 is correct [P].

## 2. Section 4: the hand proofs of "END only" and "START only" [P + X]

I checked 4(d)-(g) line by line against the derivation above, and checked every algebraic step that can be stated as an
ideal-membership or emptiness statement by a Groebner basis over Q with my own code (`handcheck_b.py`,
`logs/handcheck_b.log`). Nothing in `handcheck_b.py` reuses the author's formulas: L3, L4 come from Gram-Schmidt,
K_0, K_1 from an orthonormal basis, and the Radau nodes from the defining property of the rule.

**4(d) kernel relations [P].** END only: E_3 = ann(Fhat_3) (dimensions 5 and 1), e_6 is in it ((rho_1)_6 = 0), so
e_6 = P(C)1 + alpha v with deg P <= 3; pairing with d C^a (a <= 3) uses d C^a v = 0 (a + 2 <= 6) and gives
<t^a P> = d_6, so P = d_6 K_1. START only: Ehat_3 = ann(F_3), e_1^T = d K_0(C) + gamma rho_0. E_4 = E_3 because
rho_0 (in Fhat_2) kills E_4 and dim ann(rho_0) = 5 = dim E_3; then c^4 = P(C)1 + alpha u with t^4 - P orthogonal to P_2,
i.e. t^4 - P = L4 + beta L3. All correct.

**Exact facts [X]** (`logs/handcheck_b.log`):
- K_1 = 4(35t^3 - 45t^2 + 15t - 1), K_0 = -4(35t^3 - 60t^2 + 30t - 4), reproducing property on t^0..t^3.
- The free nodes of the 4-point rule with node 1 (resp. 0) exact to degree 6 are the roots of K_1 (resp. K_0): the
  defining cubic is K_1/140 (resp. -K_0/140). So R1 = interior Radau IIA nodes, R0 = interior Radau IA nodes. Roots real,
  simple, in (0,1) (isolating intervals).
- Radau weights are positive [P]: for an interior node r_k, the Lagrange polynomial l_k has degree 3, so l_k^2 has degree
  6 and w_k = int_0^1 l_k^2 > 0 (exact, no numerics needed). A rule on 5 distinct points exact to degree 6 is unique
  (7 x 5 Vandermonde of full column rank) [P].
- beta = 2/7 from (L4 + beta L3)(0) = 0, and L4 + (2/7) L3 = -t K_0/140.
- Column lemma 4(e): with d != 0 and c != 1 encoded by d z1 - 1, (1-c) z2 - 1, 3x - 2 - c lies in the ideal of
  {X - d p_0(c), x X - d p_1(c)}, and 2x - 1 - c in the ideal of {X + Y - d p_0, xX + Y - d p_1, x^2 X + Y - d p_2};
  with X = 0 (only stage 6 follows) the ideal is [1].
- c_k0 = 3 c_1 (from (A1)_k0 = c^2/2, (Ac)_k0 = c_1 (A1)_k0 = c^3/6, c != 0) and c_k* = 2 c_2 (from c_2 sigma = c^3/6,
  c_2^2 sigma = c^4/12) are ideal-membership statements over Q: confirmed.
- **Every terminal contradiction is a Groebner basis [1] over Q:** 4(f) c_1 = 1 (c^3/6 = c^2/2 and K_1(c) = 0);
  c_1 and 3c_1 in R1; the case |T| = 3, s = 5 (c_2 = 3c_1, 2c_1 = 1 + c_4, c_2, c_4 in R1; this confirms the note's
  argument "2c_2 = 3 + 3c_4 is impossible since c_2 < 1" without using the order of the reals); r, r' in R1 with
  2r = 1 + r'; 4(g) c_2 and 2c_2 in R0; case (a) (c_3 in R0, c_6 = c_2 = c_3/2, c_5 in R0, 3c_6 = 2 + c_5; again
  without the inequality c_6 < 1/2); case (b) (c_5 = -2 in R0); case (c) (3r = 2 + r' in R0).
  Resultants with K/4: res(K_1(t), K_1(3t)) = 70336000, res(K_1(t), K_1((1+t)/2)) = 137375/8 (the note's 8792000 is
  this times 8^3, i.e. after clearing the denominator of (1+t)/2), res(K_0(t), K_0(2t)) = 8792000,
  res(K_0(t), K_0(3t-2)) = -70336000; K_1(0) = -4, K_1(3) = 2336, K_1(1) = 16.

**4(f) END only [P].** The case split is complete: c_1 = 1, or c_1 != 1 with T = {2..5} minus S1 (S1 = class of c_1)
of size 0 (two nodes cannot integrate degree 6), 1 or 2 (impossible: all three R1 nodes need a stage, by uniqueness of the
5-point rule and positivity of the Radau IIA weights), 3 (S1 = {1, s}: s != 5 leaves stage 5 alone before stage 6;
s = 5 gives T = {2,3,4} and the second-form column lemma at j = 4) or 4 (S1 = {1}: one repeated R1 node; stage 5 must be
in the pair, and the column lemma at j = 4 or j = 3 gives 2r = 1 + r'). In each subcase, the stage j used in the column
lemma has d_j != 0 (it is alone in a Radau class with nonzero weight), c_j != 1 (c_j in R1), (rho_0)_j = 0 (rho_0 = 0)
and (rho_1)_j = (rho_2)_j = 0 (j outside the support of rho_1, and rho_2 = lambda' rho_1 since rho_2 is in
Fhat_4 = Fhat_3). The later stages have the nodes the lemma needs. I found no gap.

**4(g) START only [P].** Checked the same way: k* exists in both subcases, c_2 is not in Z0 = {0} + R0, the rule is
Radau IA with zero weight at c_2, stages 3..6 carry the three R0 nodes plus one more stage, and the three possibilities
for that stage (in S2, node 0, a repeated R0 node) are exhaustive. In (a) the conclusion S6 = {2, 6} follows already from
|S6| >= 2 (stage 6 would otherwise be alone in its class). I found no gap.

So **the branches END only (15 systems E_ij) and START only (5 systems T_i6) contain no 6-stage method of order 7 over C**
[P + X], as the note claims.

## 3. Exact certificates [X]

`certcheck_b.py` (sympy sparse polynomial ring over QQ; my own parser; `logs/certcheck_b.log`) on
`realization/rkn/order7/certs/`:

| certificate | generators | cofactors (terms, max degree) | f_i = my equations up to scalars | sum m_i f_i = 1 over Q | one coefficient changed |
|---|---|---|---|---|---|
| E12_cert_jl.cert | 38 (E12.sing) | 1441 terms, degree 7 | yes, both inclusions | **yes** | fails (as it should) |
| E12_cert2_jl.cert | 38 (E12.sing) | 1246 terms, degree 7 | yes | **yes** | fails |
| E23_cert_jl.cert | 38 (E23.sing) | 2952 terms, degree 7 | yes | **yes** | fails |

My equations: `genb.system(7, 6, "bhat0,dropb,rho0,c6=1,Rij")`, i.e. the 33 d-conditions with b = d(I-C) and the
5 nontrivial entries of rho_0, with c_6 = 1 and c_j := c_i. The 38 generators in each `.sing` file are exactly these, up to
nonzero rational factors (both inclusions). Remark: the certificates need no claim about dropping the b-conditions, since
the generators used are a subset of the full system E_ij (the b-conditions only add generators).
So E_12 and E_23 are empty over C [X], independently of the hand proof.

## 4. Generators and modular runs

**Generator [X].** `genb.py` builds the word conditions from the definitions (column w1 by applying letters right to
left; Q_w by double integration; sympy). Controls (`controls.py`, `logs/controls.log`): 33 d- and 20 b-conditions at p = 7;
the exact (6,5) method q14 satisfies all p = 6 conditions and rho_0 = 0 exactly (d_5 + 1/1000 violates 23 of 37);
Hairer's (7,7) method (Hairer 1977, Table 6, file `realization/rkn/methods_known/hairer1977_o7_s7_table6.txt`, 20 digits)
satisfies all 53 conditions to 6e-21 [N], d_7 + 1/1000 gives residual 1e-3, and its p = 8 conditions fail (8.7e-6);
identities p_0 - p_1 = (1-t)^3/6, p_1 - p_2 = (1-t)^3(1+t)/12, p_1 = (1-t)^2(2+t)/6 hold.

**Comparison with the author's msolve inputs [X]** (`cmpb.py`; sets of polynomials up to nonzero scalars modulo the
prime, variables equal, no parentheses, every coefficient in [0, p)):
- the inputs of `realization/rkn` (`~/rk_rkn/ms/lin_p7_s6_{FT,b0,FFr,TFr}_Rij_65521.ms`): **all 30** (15 E, 5 G, 5 F,
  5 T) equal to mine (`logs/cmp_author_rkn_65521.log`);
- the inputs of the note (`~/rk_rkn_o7/ms/NAME_PRIME.ms`, from `gen7.py`): **all 30 at all three primes** 65521,
  1073741789, 2147483629 equal to mine (`logs/cmp_author_order7_3primes.log`). This includes the requested E_12, T_16,
  F_16. Polynomial counts agree with the note's table (E 58, G 53, F_16 71, F_i6 72, T_16 75, T_26 74, T_i6 75).
So the note's claim that `gen7.py` reproduces the author's inputs holds (by transitivity through my generator).

**Author's outputs [M]** (read on the workstation): at 1073741789 and 2147483629, all 25 systems plus G_46, G_56 have
output [1], except F_36 modulo 2147483629, whose output file was still empty (that run was still going at the time of
reading, as the note says in Section 1 and Section 7). PC1 gives a 15-element linear basis at both primes. At 65521
(`~/rk_rkn/ms/`) all 15 E, 5 F, 5 T, and G_46, G_56 (also G_12, G_13, G_14) are [1]; G_15, G_16, G_26, G_36 have no output
(not needed).

**My runs at a new prime, 1000000007** (my inputs, current-source msolve `~/rk_msolve/inst/bin/msolve` (prints 0.11.0;
`inst` links to `inst_master`), `-g 2 -t 1`, one pinned process each, MemoryMax 8G, no swap; `logs/ms_summary.log`):

| system | result mod 1000000007 | time | peak memory |
|---|---|---|---|
| E_12 | [1] | 0 s | 15 MB |
| T_16 | [1] | 0 s | 49 MB |
| G_46 | [1] | 4 s | 50 MB |
| G_56 | [1] | 0 s | 14 MB |
| F_16 | [1] | 1538 s | 2.7 GB |
| F_26 | [1] | 435 s | 1.2 GB |
| F_36 | [1] | 1771 s | 2.6 GB |
| PC1 (control: (6,5), b = d(I-C), rho_0 = 0, nodes 0, 1/4, 1/2, 3/4, 1) | 15 linear elements, d = 7/90, 16/45, 2/15, ... (= q14) | 1 s | 6 MB |

So the whole branch "neither" (F_16, F_26, F_36 and G_46, G_56) is now empty modulo a **fourth** prime with independently
generated inputs [M]. Times and memory agree with the note's table. In addition, the author's F_36 run modulo 2147483629,
still going when the note was written, finished with [1] at 17:25 workstation time (2098 s, 2.6 GB;
`~/rk_rkn_o7/logs/ms_2147483629.log`) [M]. So the note's Section 1 claim (all 25 systems and G_46, G_56 [1] modulo 65521,
1073741789 and 2147483629) now holds without the F_36 caveat.

## 5. FINDINGS 180

FINDINGS 180 says "17 of 20 reduced (7,6) systems empty modulo 65521 and a second prime [M]". The record:
- `realization/rkn/NOTES.md` Section 3.9 and the table in Section 5 say only "17 of 20 empty mod 65521" (E_ij all 15,
  G_46, G_56) [Q, lines 400-405 and 473].
- `realization/checks/rkn_a/CHECK.md` Section 6: G_46 and E_25 modulo 1073741789 with checker A's own inputs [Q]; the
  workstation log `~/rk_chk_rkn_a/run3.log` confirms exactly these two systems (and the unstructured (4,2)..(7,5)) at the
  second prime.
- `realization/checks/rkn_b/CHECK.md`: second-prime runs only for unstructured (p, p-2) systems and generalized tableaux,
  none of the 20 reduced systems [Q, table in Section 3].
- `~/rk_rkn/ms/` holds only inputs and outputs modulo 65521.
So **the note is right: before this session only 2 of the 20 reduced systems had a second prime**, and FINDINGS 180's
phrase "and a second prime" is not supported. It should be replaced (now that the order-7 runs exist) by something like:
"E_ij: no method by a hand proof [P] (order7/NOTES.md Section 4); the branch 'neither' (F_i6) empty modulo three
primes [M], not proved" (once this note is checked and committed).

## 6. Remarks (wording only; no effect on the results)

1. Section 4(f), "res(K_1(t), K_1((1+t)/2)) != 0 (8792000 after scaling)": with K/4 the resultant is 137375/8; 8792000
   is after multiplying K_1((1+t)/2)/4 by 8. The scaling could be stated. (Nonzero either way.)
2. The F_36 caveat in Sections 1, 6 and 7 of the note (run modulo 2147483629 still going) can be removed: that run
   finished with [1] (Section 4 above). The table entry "see Section 7" can become "[1] 2098 s, 2.6 GB".

## 7. Files and reproduction

- `genb.py` (generator), `controls.py`, `cmpb.py` (comparison; `--write DIR PRIME NAMES` writes msolve inputs),
  `certcheck_b.py`, `handcheck_b.py`, `runms_b.sh` (workstation driver).
- `logs/`: `controls.log`, `cmp_author_rkn_65521.log`, `cmp_author_order7_3primes.log`, `certcheck_b.log`,
  `handcheck_b.log`, `ms_summary.log`; `ms/`: my msolve inputs modulo 1000000007.
- Reproduce: `python3 controls.py`; `python3 handcheck_b.py`; `python3 certcheck_b.py
  ../../rkn/order7/certs/E12.sing ../../rkn/order7/certs/E12_cert_jl.cert bhat0,dropb,rho0,c6=1,R12`;
  `python3 cmpb.py DIR old|new NAMES` with the author's inputs copied to DIR; on the workstation
  `./runms_b.sh CORE NAME_1000000007 ...` in a folder with `ms/`.
- Workstation folder: `~/rk_chk_o7b/` (inputs, outputs `out/`, msolve logs `logs/`, PIDs `pids.txt`).
