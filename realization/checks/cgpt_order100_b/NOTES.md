# Check B of `cgpt/order100/README.md`: 769 stages, classical order 100, rational coefficients

Date: 2026-12-15. Checker: an AI agent (check B). I did not read `realization/checks/cgpt_order100_a/` or its
workstation folder. I read `cgpt/order100/*`, `cgpt/order50/{predictor,method,moments,tableau}.py` and the data files
`cgpt/order50/{dense5,initial}.json`, but did not run or import any cgpt code. Code reused from the earlier checks of
letter B: `../cgpt_order50_b/code/engine.py` (copied unchanged as `code/engine50.py`), `../cgpt_order60_b/code/
spanclose.py` (copied, one option added) and the vector field of `../cgpt_order60_b/code/taylor.py`. Not reviewed by
a human specialist, not formalized. Verdicts per claim: `CHECK.md`.

Labels: [P] a theorem of `realization/nonlinear/build/NOTES.md` (Lemma A, Lemma B, Theorem E) applied after all its
hypotheses were checked, or an elementary algebraic argument given here; [X] exact: computed over Q, or derived from
a nonzero residue in a computation in which every division was by a unit (Section 2); [M] modulo a prime;
[I] ball arithmetic; [N] numerical; [Q] quoted.

Notation. P_k: polynomials of degree <= k; a functional on P_k is stored as its moments nu(t^0..t^k). J: integration
from 0. A stage of the construction has node x, degree k, moment row f, valuation bound v, and combinations g
(integration predecessor: sum g_j f_j = f(J .) on P_{k-1}) and m (multiplication predecessor: sum m_j f_j =
f((t-x) .) on P_{k-1}) of earlier signed rows r_j. "Forward" = the 380-stage predictor, "adjoint" = the 360-stage
linear system that is reflected into the correction. n = e = 49, g = 40 marks, I = n+1-g = 10, pi(t) = product of
(t - y) over the marks, psi(f) = int_0^1 pi(1-t) f(t) dt. SEL = 1000003 (the README's selection prime).

## 1. Results

1. **[P, X] The rational 769-stage explicit tableau defined by the README's recipe has classical order exactly 100.**
   Lemma A (nonlinear form for the 380 forward stages, linear form for the 360 adjoint stages), Lemma B and Theorem E
   with n = e = 49, g = 40, I = 10 apply; every hypothesis was checked (Section 3). 101 b.c^100 - 1 != 0 [X].
2. **[X] My rebuilt tableau modulo 1000003 is byte-identical to the README's finite-field tableau**: written in the
   format of `construct.py --output`, its SHA-256 is fa89378e7e19acf0287711eaab6cc408365843ab68514395ff47aaca23c40640,
   the value asserted in `cgpt/order100/run.sh` [Q]. (I compared the hash only; I did not run their code.)
   101 b.c^100 - 1 = 899504 mod 1000003, as stated.
3. **[M] Span closure (own code), all rooted-tree conditions:** modulo 2147483647, 2147483629 and 2147483579 every
   condition through order 100 holds (182377 candidates, rank 867 = 769 + 100 - 2, 2.5 min and 1.2 GB each); with
   P = 101 the first failing order is 101 (modulo 2147483647). The failing order-101 tree has a nonzero residue, so
   that condition fails over Q [X]; so does the bush condition (item 1).
4. **Ball replay at 32768 bits [I]** (`logs/arb32768.log`; relative radius of every entry <= 3.2e-4374):
   - every one of the 296065 decimals of `search/solutions/s769_p100_rational_1.txt` is within
     4.6e-185 max(1,|v|) of the rational tableau (the file claims 1e-180), every printed weight within 4.5e-365
     (claim 1e-249), every printed row sum within 5.0e-851 of its node (claim 1e-850);
   - max |a| = 3.2877812e1057 (README: about 3.29e1057), max |b| = 8.9890899e355;
   - 101 b.c^100 - 1 = 2.755451120613939854337567e42 +- 3.1e17;
   - every number of the factor archive `cgpt/order100/s769_p100_factors.zip` (15979 stage-data values: z-numerators
     f0, g and m weights; and the two coefficient inverses, 49 x 49 and 50 x 50) overlaps my enclosure; relative
     differences <= 6.6e-964 (forward), 8.8e-1018 (adjoint), 5.2e-816 and 1.9e-838 (coefficient inverses). So the
     archive is the factored form of this rational method, to about 800-1000 significant digits.
5. **The decimal file is not a usable numerical form of an order-100 method** [I, N]: with its numbers taken as exact,
   max_{k<100} |(k+1) b.c^k - 1| <= 1.7e-364 and the row sums are right, but 6 b.Ac - 1 = 1.5e1204 and
   24 b.AAc - 1 = 2.1e1204 (for the exact tableau both are 0; there max_i |b_i (Ac)_i| = 2.9e355, in the decimals
   2.6e1203). A Taylor test of the decimals fails at h^3 [N]. This is what the README says.
6. **The factor archive used in factored form is accurate only for low orders** [N] (Section 5): in a Taylor test on
   general nonlinear 3-dimensional systems, with my own implementation of the factored action, the scaled error is
   1e-1558 at h^1, 2e-655 at h^3, 2e-383 at h^5 and exceeds 1e-30 from h^7 on (1e6658 at h^100), for three systems;
   also on the Riccati problem of `cgpt/order100/factor_series.py`. The cause is the limited precision of the
   archive: my own factor rows to 4000 digits, used in the same code, give scaled errors <= 5.3e-1204 for h^1..h^100
   and 1e2223 at h^101 (Section 5).
7. Negative controls: all mutations of the data are rejected (Section 6).

## 2. Why the modular and ball replays compute the rational tableau

The recipe is a straight-line program over Q once its decisions are fixed: inputs are rational constants (nodes
j/1009, (i+1)/1031, j/1033, j/1039, j/1049, the data of `dense5.json` and `initial.json`, the random integers of the
seeded generators, 1/(i+1), factorials); operations are +, -, *, inversion of a scalar, and inversion of a square
matrix. The decisions are: the independent rows and pivot columns of every basis (lexicographically first, as
`piv` in the recipe), the trial columns D' of every preparation, the rank-gain tests and the success or failure of
each preparation attempt, the stopping rules of the pipelines. The README makes them all modulo SEL = 1000003. My
program (`code/build100.py select`) makes them modulo SEL with my own code, records them (661 decisions,
`choices.json` on the workstation; identical in two runs), and replays the same formulas with the decisions fixed
modulo other primes (`mod P`) and in ball arithmetic (`arb BITS`).

**Lemma (reduction).** Let p be prime, Z_(p) the rationals with denominator prime to p, and red: Z_(p) -> F_p the
reduction (a ring homomorphism). Suppose every input is in Z_(p), every scalar that is inverted has nonzero
residue, and every square matrix that is inverted has nonzero determinant modulo p. Then every value of the program
is in Z_(p), and the residue computed modulo p is its reduction. *Proof:* induction along the program. +, -, *
preserve Z_(p) and commute with red. A scalar a in Z_(p) with red(a) != 0 is a unit of Z_(p), so 1/a is in Z_(p)
and red(1/a) = 1/red(a). For a square matrix M over Z_(p), red(det M) = det red(M) != 0, so det M is a unit of
Z_(p), M^{-1} = adj(M)/det M has entries in Z_(p), and red(M^{-1}) = red(M)^{-1}. QED
`code/rings.py` checks the three conditions at every step (conversion of a rational with denominator divisible by p,
inversion of a zero residue, and inversion of a singular matrix all raise an exception).

Consequences, used throughout:
- Every matrix that the recipe inverts is nonsingular over Q, because its reduction modulo SEL is (in particular
  all basis minors, the trial minors C_D' of the preparations, the coefficient minors of Lemma B and of the
  admissibility test, the Vandermonde matrices). So the rational program is well defined with these decisions [X].
- A nonzero residue of a value proves that the rational value is nonzero [X]. A zero residue proves nothing [M].
- In ball arithmetic every computed ball contains the rational value (the same argument with enclosures; an
  inverted ball must exclude 0 and an inverted ball matrix must be certified nonsingular by arb).

Which statements are [X] and which [M]:
- [X] over Q (exact rational arithmetic): the identities of the 123 seed stages and the 27 warm-opening stages; the
  identities of the 257 adjoint pipeline stages whose combinations are structural (integration by parts) or exact
  fits in the warm engine (g and m both checked); the m-identities of the 7 degree-24 evaluations, the 10 degree-49
  evaluations and the 10 chain stages; the polynomial identities behind every integration-by-parts combination
  (1620: 711 forward, 909 adjoint, Section 3.2); psi by two independent formulas; all supports, valuation bounds,
  degrees, nodes, stage counts, the 40 marks, the H3 node test.
- [X] from nonzero residues (modulo SEL and modulo five further primes): nonsingularity of every inverted matrix;
  z != 0 at every stage; the terminal row is nonzero off its two structural zeros; zeta_s != 0; 101 b.c^100 - 1 != 0;
  the failing order-101 tree condition.
- [P] by construction, given the nonsingularity: every fit (a square full-rank system, so the identity holds on all
  columns), every preparation (Section 3.3), the evaluation and chain combinations (triangular substitution, Section
  3.4), the predictor pipeline combinations (Section 3.2).
- [M]: all 1476 predecessor identities replayed in each of the rings modulo 1000003, 2147483647, 2147483629,
  2147483579, 1000000007 and 2^61-1 (and in balls); c = A1 equal to the designed nodes; the bush conditions of orders
  1..100; the span-closure test.

## 3. Hypotheses checked

Logs: `logs/select.log`, `logs/mod_*.log`, `logs/claims100.log`.

### 3.1 Lemma A at every stage

For every stage i >= 1 of both systems (`System.add` in `code/build100.py`):
- every row in g and m is earlier and has degree >= k_i - 1;
- forward (nonlinear form): every row in m has recorded valuation >= v_i, 0 < v_i <= k_i + 1 and 2 v_i >= k_i + 1.
  By induction the recorded v_j is a lower bound for the valuation on the whole support of r_j (the support of r_i is
  {i} together with the supports of all rows in m, zero weights included), so (R3) holds for m' at order k_i - 1;
- no index in the structural support of the m-combination has the node x_i (no coincidence at all, in either
  system; the repeated seed nodes 34/19 and 196/101 are never in such a support) [X];
- z_i != 0 [X] (nonzero residue modulo every prime used);
- the two predecessor identities: [X] or [P] as listed in Section 2, and [M] in every ring.
The supports of the 28 warm-opening rows are computed exactly over Q (`exact_supports`); the recipe uses the zero
pattern of a ball assembly there. Exact supports are subsets of any valid superset, and the terminal zeros come out
the same (Section 3.5).

### 3.2 The pipelines (README, item 3)

Layer n has the functional F_n (forward: F_25 = the last degree-25 preparation, F_n = [r_n, 1 F_{n-1}(t^0),
2 F_{n-1}(t^1), ...], so F_n J = F_{n-1}; adjoint: the same recursion from the last warm row, exact over Q). Stage i
of layer n has the functional F_n P_i, P_i = prod_{j>i}(t - x_j); its m-combination is the previous stage (since
(t - x_i) P_i = P_{i-1}) or a fit at the first stage of the layer. Its g-combination, when not a fit, is the
leading-term expansion of P_i^{(u)} in the monic suffix polynomials of layer n-1-u, u = 0..deg P_i.
- [X] For every such stage and every u, sum over the expansion of coef * P_{n-1-u,index} = P_i^{(u)} exactly over Q
  (711 forward, 909 adjoint expansions); every suffix polynomial used is monic of the expected degree.
- [P] With P J = sum_u J^{u+1} P^{(u)} (from tJ = Jt + J^2; integrate (P Jq)' = P'Jq + Pq repeatedly), F_n(P_i Jq) =
  sum_u F_{n-1-u}(P_i^{(u)} q) for deg q <= k-1, which is the g-identity. This holds for any F_h, in particular for
  the implicitly defined forward F_25.
- In the adjoint system the moments are exact rationals, and the g- and m-identities of all 257 non-fit pipeline
  stages were also checked directly over Q [X].

### 3.3 The preparations (README, item 4)

A preparation is defined by its trials T_0..T_{q-1}, the basis rows L (degree >= k-1, valuation >= v), the pivot
columns D, and the trial columns D'. wg = G_D L_D^{-1}, wm = M_D L_D^{-1} (G = trials composed with J, M = with
(t - x)); C = the residuals of G - wg L and M - wm L on all columns outside D, stacked (2|other| x q); a_0 = 1,
a_{D'} = -C_{D'}^{-1} C_0, other a_t = 0; f = a T, g = a wg, m = a wm.
[P] If L_D and C_{D'} are nonsingular over Q, then sum g_j L_j = a G on every column (on D by construction, off D
because C a = 0), and the same for m; so both predecessor identities hold over Q. This does not need the rank of the
whole pool of rows over Q to equal its rank modulo SEL (the rows not chosen are not used). Nonsingularity: [X] by
Section 2. Used for: 12 forward preparations at degree 25 (trials: one random row and the unit rows), 5 forward and
10 adjoint "fill" preparations in the pipelines (with the rank-gain test), the 10 forward preparations at degree 48,
the 10 descending adjoint preparations and the adjoint base stage (a single trial psi_0 with no free column, so its
moment row is psi_0 exactly).

### 3.4 Evaluations and the chain

- Forward, degree-24 evaluations at (i+1)/1031 (i < 7): f = evaluation, m = 0 (so (t - x) f = 0 exactly [X]), g a
  fit; v = 25 = k+1 (Lemma A with m' = 0).
- Forward, degree-49 evaluations at j/1033 (j = 1..10): f = evaluation on P_49, m = 0, v = 50 = n+1. g is the
  triangular substitution: with preparation j having f = T_j + sum_{i<j} a_i T_i + sum_{i<j} a'_i E_i (T_i the
  integral over [0, y_i], E_i the evaluation at y_i on P_48), g = e_prep - sum a_i rep_i - sum a'_i e_eval_i
  represents T_j, by induction [P]. Checked in every ring [M].
- Adjoint chain (README: "ten ascending stages realize the psi_j"): psi_10 = psi on P_59 (computed twice, [X]),
  psi_{j-1} = psi_j((t - j/1039) .); the descending preparation j has trials psi_j J, psi_0..psi_{j-1} composed with
  J or not, psi_1..psi_{j-1}; the base stage has f = psi_0 on P_49; chain stage j (node j/1039) has f = psi_j on
  P_50, m = (chain stage j-1 or the base, weight 1) [X], g the triangular substitution [P].

### 3.5 Dense output, admissibility, H1, H2, H3, the marks

- Lemma B: the forward rows of degree >= 48 have rank 49 on P_48 (`coefficients(48)`; nonsingular modulo SEL, [X]).
  All of them have valuation bound >= 25, so they are good rows of order 48 with (R3) (2*25 >= 49), hence k-rows of
  order 48 (Lemma 0). So the predictor has dense order n = 49 [P].
- Marks: stage 0 (v = 66) and the ten degree-49 evaluations at j/1033 (v = 50 = n+1) are the existing marks; the
  other 29 (52/55, 681/1009, j/1049 for j = 1..27) are evaluated as Y(x); the 40 marks are distinct; I = 10 [X].
  Theorem E's Lagrange modification uses l_a of degree <= 10 at the 11 existing marks.
- Admissibility at e = 49: the adjoint rows of degree >= 49 have rank 50 on P_49 [X].
- H1, H2 [P]: rho = the signed row of the last chain stage (adjoint stage 360, one-based). By Lemma A (linear form)
  with m = (r_{j-1}, 1), r_j (C - x_j) = r_{j-1}. So rho C^i is in the span of r_10, ..., r_{10-i} (r_0 = the base
  stage), with functional psi(t^i .). The chain rows have order 50 = e+1, the base row order 49 = e. So rho C^i has
  order e+1 for i <= 9 (H2) and order e for i <= 10 (H1).
- H3 [X]: rho is structurally zero exactly at adjoint stages 2 and 349 (one-based; nodes 3/55 and 328/1009); stage
  349 is the last descending preparation, which is not in the support of any later m-combination. At every other
  stage rho_s has a nonzero residue. 1 - c_s is a mark exactly at these two stages (1 - 3/55 = 52/55, 1 - 328/1009 =
  681/1009), and no adjoint node is 1.
- The pool is the README's: the pilot run of the correction (with the marks j/1049, j = 1..29) has the same two
  terminal zeros; their reflections 52/55 and 681/1009 replace 28/1049 and 29/1049, and the second run gives the same
  zeros, as `construct.py` does.
- Theorem E then gives classical order n + e + 2 = 100 [P], with 380 + 29 + 360 = 769 stages [X]. The assembled
  tableau is strictly lower triangular (structurally: the reversed adjoint rows use G only through A2, which is
  strictly lower triangular), and c = A1 equals the designed nodes (every ring [M], balls [I]).

### 3.6 The zero-weight convention

As at orders 50 and 60, Theorem E's z_s = 1 at stages with rho_s = 0 is applied in the generalized form of the adjoint
system (zt = the z of the Lemma A construction). That is what `construct.py`'s `join` does, and the SHA-256 match
confirms that the README's tableau is this one. Any nonzero choice gives order 100 (`../cgpt_order50_b/NOTES.md`,
Section 4).

## 4. Program and reproduction

`code/build100.py` (my implementation of the recipe, written from the README and from reading `construct.py` and the
order-50 modules), `code/rings.py`, `code/compare.py`, `code/engine50.py` (order-50 seed and the warm opening, exact),
`code/seed50.py`, `code/claims100.py`, `code/negative100.py`, `code/spanclose.py`, `code/taylor100.py`,
`code/decimals100.py`, `code/riccati100.py`. Python 3.12, python-flint 0.9.0, numpy. On the workstation, in a folder with `code/`, and
`data/` holding `dense5.json`, `initial.json` (from `cgpt/order50/`, data only), the decimal file, the factor zip:

    python3 code/seed50.py data/seed.json data                                   # 256 s, exact order-50 seed (124 rows)
    python3 code/build100.py select run data/seed.json data                      # 36 s (52 s with exact checks), 0.25 GB
    python3 code/build100.py mod 2147483647 run data/seed.json data              # 36 s each prime
    python3 code/build100.py arb 16384 run data/seed.json data DECIMALS ZIP     # see Section 5
    python3 code/spanclose.py run/tableau_mod_2147483647.txt 100 2147483647     # 2.5 min, 1.2 GB; 101 -> fails at 101
    python3 code/claims100.py run/summary_mod_1000003.json
    python3 code/negative100.py run data/seed.json data
    python3 code/decimals100.py DECIMALS 8192
    python3 code/taylor100.py fac ZIP 1 101 12288                               # 17 min, 1.3 GB
    DUMP_FACTORS=4000 python3 code/build100.py arb 32768 run32k SEED DATA DEC ZIP  # own factor rows, 37 min, 5.2 GB
    python3 code/taylor100.py fac run32k 1 101 16384                            # own rows (TRUNC=1000 env: cut)
    python3 code/riccati100.py ZIP 42 12288

The tableau modulo 1000003 (`run/tableau_mod_1000003.txt`, 4.0 MB, sha256 fa89378e...) and the other modular
tableaux are kept on the workstation (`~/rk_cgpt_order100_b/run/`), not in the repository; each is regenerated in
36 s.

## 5. Ball arithmetic, the decimal file and the factor archive

**Ball replay.** The same program in arb balls with the recorded decisions (`build100.py arb BITS`). At 16384 bits
(`logs/arb16384.log`, 9 min, 2.3 GB) the stage data already agree with the archive, but the assembled tableau has
radii up to 1e16 relative, too wide for the decimal comparison. At 32768 bits (`logs/arb32768.log`, 37 min, 5.2 GB)
every entry has relative radius <= 3.2e-4374, and the comparisons of Section 1, item 4 are rigorous [I]. There
6 b.Ac - 1 and 24 b.AAc - 1 enclose 0 (radii 8e-4308 and 1e-4246), and so do all bush conditions with d <= 99.

**Decimal file** (`logs/arb32768.log`, `logs/decimals100.log`, `logs/taylor_dec_1.log`). Every printed number is as
accurate as the file's header says, but the rounded numbers define a different method. Entries up to 3.3e1057 are
rounded at relative 1e-180 and then multiplied by weights up to 9e355. This leaves residuals of 1e1204 in the order-3
and order-4 conditions that contain A (Section 1, item 5). The quadrature conditions and the row sums survive
because the file was written to keep them. Taylor test of the decimals at 8192 bits [N]: scaled error 8e-365 at h^1,
1.3e-364 at h^2, 1.2e1204 at h^3.

**Factor archive in factored form** (`code/taylor100.py`, class `FactoredMethod`; the ordinary tableau is never
formed). For one block, A_gen = r^{-1} Gw r, where r is the unit lower triangular matrix of signed rows and Gw holds
the g weights, so A_gen K needs one product and one triangular solve. Theorem E's assembly is then applied to the
stage-by-column matrix K: the dense output B, the Lagrange correction, F, G, and the reflected adjoint block
A2 = (r^{-1} Gw r)^T, which is applied by a transposed solve. The archive's numbers enter as midpoints; everything
else is computed at the stated precision. Results [N]:

| factor data | precision | max abs(A1 - c) | first h^m with scaled error > 1e-30 | error at h^100 | at h^101 |
|---|---|---|---|---|---|
| archive (zip) | 12288 bits | 3.2e-762 | 7 (three 3-dimensional systems; also the Riccati problem) | 1.6e6658 | 5.1e6659 |
| archive (zip) | 24576 bits (h^1..h^6) | 3.2e-762 | errors identical to 12288 bits | | |
| own rows, 4000 digits | 16384 bits | 6.4e-3873 | **101** (max 5.3e-1204 for h^1..h^100) | 5.3e-1204 | 1.1e2223 |
| own rows cut to 2000 digits | 16384 bits | 1.8e-1872 | 64 | 8.5e796 | |
| own rows cut to 1000 digits | 16384 bits | 1.8e-873 | 42 | 4.6e1796 | |

Logs: `logs/taylor_fac_{1,2,3}.log`, `logs/taylor_fac_test24k.log`, `logs/riccati_archive.log`,
`logs/taylor_own_16k.log`, `logs/taylor_own_t2000.log`, `logs/taylor_own_t1000.log`.

Controls:
- The archive with a(200,100) += 1, a(200,1) -= 1 fails at h^3 (`logs/taylor_fac_1_perturbed.log`).
- Assembling the archive into an ordinary tableau at 12288 bits, instead of applying it in factored form, makes b.1
  wrong by 1e545 (`logs/taylor_ordinary_from_factors_perturbed.log`; the line m = 1 does not depend on the
  perturbation).

Conclusions:
- My factored action is correct: with accurate factors it gives order 100 and fails at order 101, as the theory says.
- The data accuracy needed grows with the order. Each further nested application of A amplifies a data error by a
  large factor: about 1e127 already for A1, and more at the jumps near h^50, h^79 and h^92. The archive's 800-1000
  digits suffice only up to h^6. Some entries are less accurate than that: the archive does worse than my own rows
  cut to 1000 digits.
- The README's numerical evidence for the factored form ("scaled residuals below 5e-672 through order 100") is the
  output of `factored.py`. That script applies A once (to c) and then tests only the conditions b.(c^k o Ac) and
  b.(c^k o (Ac)^2). My test reproduces that size at h^3 (2e-655), but those conditions do not test the nested trees.
- `cgpt/order100/series.log` reports errors below 1e-1130 through degree 42 for the Riccati problem. With the
  archive's numbers and my code, that problem fails from h^7. I cannot tell which factors that log used; it is not
  reproducible from the archive [N].

**Recommendation for `search/solutions/`.**
- The decimal file should not stand as the numerical representation of this method. It is an accurate rounding of
  the entries, but numerically the rounded tableau has order 2.
- An ordinary decimal tableau would need thousands of significant digits per entry: a 296065-entry file of that kind
  is hundreds of megabytes. The Taylor test of my 32768-bit ordinary tableau was still running when I reported.
- The usable numerical form is the factored one with about 4000 significant digits: my own factor rows
  (`own_forward.moves` and `own_adjoint.moves`, 42 + 41 MB on the workstation, in the archive's layout), applied as in
  `FactoredMethod`. Alternatively, store the exact recipe with the recorded decisions (`choices.json`, 138 KB), from
  which the rows are regenerated in 37 min.
- The archive in `cgpt/order100/` is too short for any order above 6.

## 6. Controls

- Span closure: the 11-stage order-8 method `realization/nonlinear/build/methods/order8_s11.txt` passes order 8 and
  fails at 9; the 769-stage tableau with a(769,2) += 1, a(769,1) -= 1 (row sum kept) fails at order 3; with
  a(200,100) += 1, a(200,1) -= 1 it fails at order 7 (b_200 has residue 0 modulo the prime, so the order-3 tree does not see
  this row) [M].
- `negative100.py` (log `logs/negative100.log`), each case after an unmodified positive control that goes through
  with first nonzero bush defect at d = 100:
  1. a g weight of seed stage 50 + 1: rejected (predecessor identity);
  2. a seed valuation bound raised by one: rejected (valuation rule of Lemma A);
  3. one integration-by-parts coefficient in forward layer 40 doubled: rejected (exact polynomial identity);
  4. the first chain stage moved off its node: rejected (chain m-identity);
  5. the mark 681/1009 replaced by 682/1009: rejected (H3);
  6. psi_10(t^3) + 1 (a consistent construction for the wrong functional): accepted by the stage checks, but the
     bush condition fails already at d = 49;
  7. a recorded trial-column decision shortened: rejected (preparation not square);
  8. a recorded pivot column replaced by a free column: rejected (singular minor).

## 7. Open

- A Taylor test of my 32768-bit ordinary tableau (exact data, midpoints) was started and stopped unfinished after
  the replay part (`logs/arb32768_taylor_stopped.log`), so the number of digits an ordinary decimal tableau would need
  was not measured.

- The explicit rational entries were not written out (heights: entries up to 3.3e1057 in absolute value; the
  exact object is specified by the recipe, the seeds and the 661 recorded decisions).
- The order conditions over Q without the theory: span closure was run modulo three primes only.
- The README's replay (`run.sh`, `audit.py`, `factored.py`) was not run (no cgpt code is run).
