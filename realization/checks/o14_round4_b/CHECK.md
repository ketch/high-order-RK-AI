# Check B of ChatGPT's round four, order 14 with 24 stages (A2 assignments)

Date: 2026-12-11. Checker B (independent computation). Sources read: `cgpt/order14-24/round4.md`,
`quartic-certificate.md`, `round4.log`, `round3.md`, `interior/README.md`, `interior/end_checks/README.md`,
`interior/last_pair/README.md`; our notes `realization/one_more/order14_24_finish/NOTES.md` and
`realization/one_more/order14_24_branches/NOTES.md`; FINDINGS 208. Nothing in `cgpt/` was edited, and no
ChatGPT code was imported or run. All code in `code/` was written for this check (Julia with Nemo/FLINT and
Groebner.jl; one Python summary script). Definitions were taken from the formulas in the documents.

Labels: [P] proof by hand, [X] exact over Q, [M] modulo a prime, [N] numerical, [Q] quoted (location given),
[H] heuristic.

## Notation

- f = f_1 t + ... + f_5 t^5 and g = g_1 t' + ... + g_5 t'^5 are the left and right central quintic shapes
  (t' = 1 - t), w is the central node, and B(t^a, t'^b) = a! b!/(a+b+1)!.
- The eight central forms are B(Op f, g) = 0 for Op = (t-w), (t-w)t, (t-w)J, (t-w)t^2, (t-w)tJ, J^2, tJ^2, J^3,
  with J t^i = t^{i+1}/(i+1) ([Q] `interior/README.md`, the list "Lf, Lxf, LJf, ...").
- h = (1,3,-4,7,13) and y = (5,-2,9,4,-7) as in round4.md.
- Q is the left common-quartic 4x4 determinant of round3.md ("A four-by-four quartic test").
- I(S) = Res_{7,12}(F,B) / (Res_{3,3}(D,E)^3 J4^15) is the degree-69 prefix invariant
  ([Q] `interior/end_checks/README.md`, "Removing the rank-three Hankel factor"), with the moments
  S_i(sh, c) = B(t^i, (t' - c) sh), i = 1..7.  I_L = I(S(g, 1-w)) and I_R = I(S(f, w)), which is the
  round4.md convention "I_R: exchange f, g and w, 1-w".
- A tilde means evaluation at f/h(f), g/h(g). Norms are products over the 40 moving points of the residual
  central curve above w.
- Psi^mix_z = H_f^69 H_g^4 Norm(Q~ + z I_R~) (degree bound 11,885) and
  Psi^reg_z = (H_f H_g)^69 Norm(I_L~ + z I_R~) (degree bound 20,010).
- NQ = H_f^2 H_g^4 Norm(Q~), NIL = H_g^69 Norm(I_L~), NIR = H_f^69 Norm(I_R~) (separate norms).
- p1 = 2,147,483,629 and p2 = 1,073,741,789 (both prime; not used by ChatGPT, whose primes were 65,537,
  1,000,003 and the first 45 primes above 10^8, nor by our finish notes, which used 1,000,003 and 998,244,353).

## Verdicts

| Claim (round4.md) | Verdict | Evidence here |
|---|---|---|
| Mixed same-point norms (common quartic left, regular right) at z = 1, 2 have rational gcd w^240 | **Confirmed** as far as checked: upper bound [M] at two new primes (independent code), lower bound ord_0 >= 240 [N] | Sections 1, 2 |
| Regular/regular norms have rational gcd w^833 (w-1)^833 | **Confirmed** likewise: [M] at two new primes, ord_0 = 833 [N], w = 1 by the reflection identity ([P], checked [X]/[M]) | Sections 1-3 |
| Degree bounds 11,885 and 20,010 | **Confirmed** [M]: both interpolants attain exactly these degrees at p1 and p2 | Section 1 |
| The 19-row table of local orders at w = 0 gives the lower bounds 240 and 833 | **Confirmed numerically** [N]: on every one of the 40 sheets the numerical orders of Q~, I_L~, I_R~ are >= the table's bounds, and the minima used in the two columns are attained exactly; totals 240 and 833. Not re-derived exactly. | Section 2 |
| Reflection identity Psi^reg_z(1-w) = z^40 Psi^reg_{1/z}(w) | **Confirmed**: its geometric input is exact [X]; the identity itself holds modulo p1 and p2 with constant exactly 1 in our normalization [M] | Section 3 |
| Exclusion of the common-quartic/regular and regular/regular assignments over every field of characteristic 0 | **The logic is correct** [P]; the conclusion holds given (a) ChatGPT's exact Puiseux lower bounds (here confirmed only numerically) and (b) the quoted structural facts listed in Section 4 | Section 4 |
| Common quartic / common quartic (eleven-generator certificate) | **Not checked** here (outside the scope given) | - |
| B–B remains open | **Agreed** [Q]: round4.md gives finiteness and size bounds only | Section 5 |

No error was found in the claims checked. Two remarks (not errors): many single-cut lower bounds in the
table are not sharp (Section 2), and the multiplicities at w = 0 are essential to the exclusion (Section 4).

## 1. Same-point norms modulo two new primes (independent code)

**Method.** `code/fibre.jl`, `code/nodes.jl`. At each integer node w0 in 2..20101 and each prime:

1. The moving fibre is computed by a Groebner basis (Groebner.jl, degree-reverse-lexicographic) of the eight
   central forms in the chart f_1 = g_1 = 1, with u f_5 g_5 = 1 adjoined. The ten constant sections all
   have an outer coefficient zero, so they lie outside this chart. A node is accepted only if the quotient
   has dimension exactly 40, the class of Y = y.f is cyclic (Krylov rank 40), its minimal polynomial m(Y) is
   squarefree, all nine chart equations vanish on the recovered parametrization, and the 9x9 Jacobian is a
   unit modulo m. Thus the chart fibre consists of 40 distinct simple points.
2. m is factored over F_p. On each factor field F_p[Y]/m_k, f and g are evaluated and the cuts
   Q, I_L, I_R are computed directly from the documented formulas (Sylvester determinants with prescribed
   degrees 7,12 and 3,3; J4 the 4x4 Hankel determinant). The identity sum a_i m_i = 0 (S(J^2 f) = 0) is
   asserted at every point.
3. Field norms give, at the node, the chart norms of h(f), h(g), Q, I_L, I_R,
   X_mix(z) = Q h(f)^67 + z I_R h(g)^4 and X_reg(z) = I_L h(f)^69 + z I_R h(g)^69 for z = 1, 2, 3, 1/2.
4. Normalization (`code/post.jl`, `code/postlib.jl`): the chart norm of h(g)/g_1 is a rational function
   A_g/B_g; it is reconstructed from 300 nodes (degree bounds 125/125) and checked on 400 more. We found
   deg A_g = deg B_g = 125 at both primes, so there is no cancellation, and B_g is the norm of the section
   g_1 (likewise B_f for f_1). Then Psi^mix_z = B_f^69 B_g^4 Norm_chart(X_mix(z)),
   Psi^reg_z = (B_f B_g)^69 Norm_chart(X_reg(z)), NQ = B_f^2 B_g^4 Norm_chart(Q), and so on. Each is
   interpolated from (degree bound + 1) nodes and checked at all remaining nodes.

The prefix-invariant transcription was tested first (`code/test_basic.jl`): along three random lines in
S-space, Res(F,B)/(Res(D,E)^3 J4^15) is a polynomial of degree exactly 69, and I(lambda S) = lambda^69 I(S)
[M]. This confirms the division identity quoted from `interior/end_checks/README.md`.

**Results** (`logs/post_2147483629.log`, `logs/post_1073741789.log`); identical at both primes [M]:

| Quantity | Result at p1 and at p2 |
|---|---|
| Accepted nodes | 20,100 of 20,100 (no rejection of any kind) |
| deg A_f, B_f, A_g, B_g | 125 each; ord_0 A_g = ord_1 A_g = 0 (so H_g has order 0 at both ends); ord_1 B_g = 89 |
| deg NQ, NIL, NIR | 910, 11,385, 11,385 (= bounds); extra nodes agreeing: 19,189, 8,714, 8,714 |
| ord_0 of NQ, NIL, NIR | 244, 1,756, 1,032 (ord_1: 0, 1,032, 1,756) |
| deg Psi^mix_z, z = 1, 2, 3, 1/2 | 11,885 (= bound), 8,214 extra nodes agree; ord_0 = 240, ord_1 = 0 for each z |
| deg Psi^reg_z, z = 1, 2, 3, 1/2 | 20,010 (= bound), 89 extra nodes agree; ord_0 = ord_1 = 833 for each z |
| gcd(Psi^mix_1, Psi^mix_2), also with Psi^mix_3 | **w^240** |
| gcd(Psi^reg_1, Psi^reg_2), also with Psi^reg_3 | **w^833 (w-1)^833** |
| gcd(NQ, NIR) | w^244 (2w-1)^10 B(w)^2, B = 66w^4-132w^3+84w^2-18w+1 (B splits into two quadratics mod p2, four linear factors mod p1) |
| gcd(NIL, NIR) | w^1032 (w-1)^1032 (2w-1)^70 B(w)^34 |
| NQ divides NIL | yes |

These reproduce the finish notes and round4.md exactly (orders 244, 1756, 1032; the same gcd patterns).

**Comparison with the finish notes where they overlap** (`code/compare_finish.jl`,
`logs/compare_finish_1000003.log`): our code was also run at p = 1,000,003 on nodes 2..1201. For each of
NQ, NIL, NIR, Psi^mix_{1,2,3}, Psi^reg_{1,2,3}, the ratio (our value)/(finish value) is the same constant at
all 1,200 nodes [M]. The finish values used ChatGPT's fibre routine and ChatGPT's H_g normalization, so this
also shows that our normalizer B_g agrees with ChatGPT's H_g/Norm(h(g)) up to a constant.

**Positive control** (`code/ctrl.jl`, `code/post_ctrl.jl`, `logs/post_ctrl_2147483629.log`): the same-end
norm Pf^2 Pg^69 Norm_chart(Q h(g)^65 + z I_L h(f)^2), z = 1, 2, 3, at p1 (11,700 nodes, none rejected) has
degree 11,635 (= bound) and its gcd over z is exactly NQ (degree 910, with the full factor pattern) [M].
So the same-point construction does detect genuine common zeros at the same point.

## 2. Local orders at w = 0 (numerical Puiseux check)

**Method** (`code/smallw_lib.jl`, `code/track.jl`, `code/summarize_track.py`).

- Start: the exact moving fibre at w = 1/100 over Q (Groebner basis over Q, exact characteristic polynomial
  of Y and exact parametrization), certified root isolation (Arb), Newton refinement of the roots at about
  85,000 bits, then the 40 points in the chart h(f) = h(g) = 1.
- Path: an arc from 1/100 to e^{0.7i}/100, then the ray arg w = 0.7 inward. A first attempt along the real
  axis stalled at w ~ 0.0078745 (step size forced to 1e-22 by the radius estimate), which indicates a
  branch point on the real axis there; the complex ray avoids it.
- Each step: Taylor series of every sheet to order 30 (solved order by order from the bilinear system), step
  length min(|w|/4, rho/4) with rho the estimated radius of convergence, Newton corrector at 512 bits. A step
  is accepted only if every predictor error is at least 10^8 times smaller than the minimal distance
  between sheets. Worst ratio over the whole path to |w| = 1e-8: 10^-10.8; minimal sheet separation at
  1e-8: 10^-16.8.
- At |w| = 10^-k (k = 3..8) every point is refined by Newton at 12,000 bits (residual < 10^-3570), and the
  normalized cuts Q~, I_L~, I_R~ and their logarithmic derivatives w v'/v along the sheet are evaluated
  (tangent by implicit differentiation, step 2^-300). As w -> 0, w v'/v tends to ord_w v on that sheet.
- Sheets are assigned to table rows by their limits f(0) (h-normalized) and g_1(0), read from
  `cgpt/order14-24/round4.log`. Rows 11 and 13, 14 and 17, 15 and 18 share a limit point and are compared
  together; row 5 (algebraic g(0)) is matched by the value of g_1 seen in our numerics.

**Results [N]** (`data/trk_1e-*.txt`, `logs/summary_phi0.7_1e-*.txt`). Orders in w-units (the table's
t-order divided by e):

| Row(s) | Sheets | Numerical orders (Q~, I_L~, I_R~) at 1e-8 | Table lower bounds / e |
|---|---:|---|---|
| 0 | 1 | (0, 0, 0) | (0, 0, 0) |
| 1 | 1 | (2, 34, 0) | (1, 0, 0) |
| 2 | 1 | (0, 0, 0) | (0, 0, 0) |
| 3 | 2 | (1, 3, 0) each | (1, 0, 0) |
| 4 | 1 | (0, 12, 24) | (0, 12, 23) |
| 5 | 2 | (0, 6, 24) each | (0, 6, 14) |
| 6 | 1 | (4, 44, 24) | (4, 42, 24) |
| 7 | 2 | (2, 16, 24) each | (2, 16, 24) |
| 8 | 2 | (2, 10, 24) each | (2, 10, 24) |
| 9 | 3 | (4, 19, 24) each | (4, 19, 24) |
| 10 | 5 | (6, 50, 24) each | (6, 34, 24) |
| 11 + 13 | 2 + 4 | (11, 79, 24) x2, (9, 69, 24) x4 | (11, 24, 24) x2, (9, 27, 24) x4 |
| 12 | 2 | (6, 26, 48) each | (6, 26, 44) |
| 14 + 17 | 1 + 2 | (4, 27, 24), (10, 52, 48) x2 | (4, 25, 24), (10, 48, 48) x2 |
| 15 + 18 | 2 + 4 | (14, 108, 24) x2; e = 4 cycle: (12, 96, 30) each, see below | (14, 24, 24) x2, (12, 30.25, 30) x4 |
| 16 | 2 | (8, 36, 60) each | (8, 36, 54) |

- Convergence: on the 36 sheets outside the e = 4 cycle the log-derivatives are within 7.5e-3 of integers
  at 1e-8; the two largest deviations are on the two e = 2 sheets of row 11, and every other sheet is within
  1.2e-3. On the e = 4 cycle
  (row 18) the single-sheet values still deviate by up to 0.06 at 1e-8, shrinking by a factor about
  10^(-1/4) per decade, as expected for a w^(1/4) correction; the sums over the cycle are
  (47.99992, 384.0012, 119.99991) at 1e-8, i.e. 4 x (12, 96, 30).
- At |w| = 1e-10 (worst predictor/separation ratio 10^-8.3, minimal separation 10^-21.8): the same totals;
  e = 4 cycle sums (47.999999, 384.000012, 119.999999), single e = 4 sheets within 0.02 of (12, 96, 30), all
  other sheets within 7.5e-4 of integers (`logs/summary_phi0.7_1e-10.txt`).
- The run then stopped itself at |w| = 7.5e-11 (fail-fast safety test: predictor error 10^-30.4 against
  minimal separation 10^-22.5, i.e. less than the required factor 10^8 at 512-bit tracking precision); the
  target 1e-12 was therefore not reached. Nothing after 1e-10 is used.
- Totals at 1e-8: sum over sheets of min(ord Q~, ord I_R~) = **240**; of min(ord I_L~, ord I_R~) = **833**.
  Also sum ord Q~ = 244, sum ord I_L~ = 1,756, sum ord I_R~ = 1,032: the numerical characteristic-zero
  orders of NQ, NIL, NIR at w = 0 equal the modular orders of Section 1.
- Every sheet's numerical orders are >= the table's lower bounds, and in every row the minimum entering the
  mixed or regular column is attained exactly (so no row bound used in the totals is slack). Several
  single-cut bounds are slack (rows 1, 4, 5, 6, 10, 11, 12, 13, 14, 15, 16, 17, 18), consistent with their
  "inexact" flags in round4.log; this does not affect the totals.

Cross-check along a second ray, arg w = 2.0 (same code, different path; `data/trkB_1e-*.txt`,
`logs/summary_phi2.0_1e-8.txt`, `logs/track_phi2.0.log`): at |w| = 1e-8 the same row assignment and the same
rounded orders on all 36 sheets outside the e = 4 cycle, the same totals (240, 833; 244, 1,756, 1,032),
and e = 4 cycle sums (48.00004, 383.99934, 120.00005). This run was stopped by us after 1e-8.

What this shows: [N] the lower bounds 240 and 833 of the table are the actual characteristic-zero orders,
and the row structure (e, d, limits, orders) of the table is right. What it does not show: an exact
derivation. Our check of the endpoint orders is numerical; the [P, X] status of the table rests on
ChatGPT's exact Newton-polygon computation over its CRT-reconstructed curve (verified by them with exact
identities), which we did not redo.

## 3. Reflection identity

- [X] (`code/test_basic.jl`) Over Q(w), the span of the eight forms at w, transposed (f <-> g), equals the
  span at 1-w (rank 8 for the union). So (w, f, g) -> (1-w, g, f) maps central fibres to central fibres.
- [P] By the definitions, I_L at the reflected point is I(S(f, w)) = I_R at the original point, and vice
  versa. Hence the factor at each sheet of Norm(I_L~ + z I_R~) at 1-w equals z (I_L~ + z^{-1} I_R~) at w,
  giving Psi^reg_z(1-w) = z^40 Psi^reg_{1/z}(w) times the ratio of the prefactors (H_f H_g)^69, which is
  reflection symmetric.
- [M] At p1 and p2: Psi^reg_1(1-w) = Psi^reg_1(w) and Psi^reg_2(1-w) = 2^40 Psi^reg_{1/2}(w) exactly (constant 1
  in our normalization); NIR(w) is proportional to NIL(1-w); B_f(w) ~ B_g(1-w) and A_f(w) ~ A_g(1-w).

## 4. The logical step to emptiness, and whether the multiplicities are needed

Re-derivation (mixed case; the regular case is the same with the factor (w-1)^833 from Section 3):

1. [Q] A physical pair with this assignment gives a central pair (f, g) at a node w0 with w0 != 0, 1, all
   four outer coefficients nonzero, lying on the residual (moving) curve, with Q = 0 (common-quartic left
   end; round3.md) and I_R = 0 (regular right end, using J4 != 0; `interior/end_checks/README.md`).
2. [P] Then the homogeneous section sigma_z = Q h(f)^67 + z I_R h(g)^4 (homogenized in the node) vanishes at
   that point for every z, so Psi^mix_z(w0) = 0 for every z, including when h(f) or h(g) vanishes there.
3. [P] Let G = gcd over Q of Psi^mix_1 and Psi^mix_2. Then (w - w0) divides G over the algebraic closure.
4. [P, M] Upper bound. If p does not divide the leading coefficients of the primitive integer Psi^mix_1,
   Psi^mix_2 (full degree modulo p), then the primitive G divides both in Z[w], G mod p has full degree and
   divides gcd(Psi_1 mod p, Psi_2 mod p) = w^240. Hence deg G <= 240 and every root of G reduces to 0 at
   every place above p. This step is a theorem; only its input (that the interpolants are the reductions of
   the rational Psi_z) is a modular computation. That input now has two independent implementations at four
   primes (ChatGPT and the finish notes at 1,000,003 and 998,244,353; ours at p1, p2; and agreement node by
   node at 1,000,003).
5. [N here; P, X by ChatGPT] Lower bound. w^240 divides Psi^mix_z in Q[w] for every z (endpoint orders from
   the table, Section 2).
6. [P] Hence G = w^240 (up to a constant), so w0 = 0, contradicting w0 != 0.

**Are the multiplicities needed? Yes.** Steps 4 and 5 together are what make the statement exact. Step 4
alone (at any number of primes) leaves possible characteristic-zero common roots w0 != 0 that are p-adically
close to 0 at every prime used; without a height bound, more primes cannot exclude them (the finish notes
said this too). With step 5, the claim "the full rational gcd is exactly w^240 (resp. w^833 (w-1)^833), so
there is no other common root" is a characteristic-zero statement, not a statement modulo primes: it is
proved given (i) the exact endpoint orders and (ii) one correct modular reduction of full degree. Our check
supports (ii) independently and confirms (i) numerically only.

Correctness of the node values (what step 4 relies on), as derived here:
- [P] At an accepted node the 40 simple chart points modulo p lift by Hensel's lemma to 40 distinct points
  over the p-adic integers with all four outer coefficients nonzero; [Q] at w0 != 0, 1 there are at most 40
  admissible central pairs, all on the residual curve (`interior/end_checks/README.md`, "All admissible
  middle nodes are covered"). So these are exactly the moving points, and the chart norms are p-integral with
  the computed reductions.
- [P, M] The normalizers: deg A_g = 125 = deg H_g ([Q] hyperplane degree 125, `interior/last_pair/README.md`)
  rules out cancellation between the norms of h(g) and g_1, so B_f^69 B_g^4 Norm_chart(.) is the norm of the
  section up to a constant. Full degree 11,885 / 20,010 and agreement at thousands of extra nodes confirm this
  [M].

Other dependencies used but not checked here: the necessity of Q = 0 and of I = 0 at the two opening types
and J4 != 0 [Q, round3.md and `interior/end_checks/README.md`]; that physical middle nodes avoid 0 and 1
[Q, round4.md]; the residual-curve structure (degrees (125,125,40), ten constant sections with multiplicities
1,1,...,5,5) [Q]. Our computation is consistent with all of these (exactly 40 chart points at all 40,200
nodes, hyperplane degree 125).

## 5. What remains open for order 14 with 24 stages

- **B–B**: all seven state pairs (I-alpha/II-beta, I-beta/I-beta, I-beta/II-alpha, I-beta/II-beta,
  II-alpha/II-alpha, II-alpha/II-beta, II-beta/II-beta). round4.md proves them finite with source-point bounds
  (11,700 to 1,773,486) and excludes some sections, but gives no emptiness certificate [Q, round4.md, "Global
  sizes for the outstanding B–B systems"]. We did not check those B–B statements.
- **Exactness of the endpoint orders** (step 5 above): ChatGPT's exact computation; confirmed here only [N].
  An exact independent rederivation (e.g. our own reconstruction of the integer curve P(w,Y) and Newton
  polygons, or exact Puiseux series of the bilinear system at the 16 limit points) would raise A2
  mixed and regular/regular to independently checked [X].
- **Not checked here**: the common-quartic/common-quartic certificate (quartic-certificate.md), branch 2
  (FINDINGS 208: claimed by ChatGPT, unchecked), and the round-four B–B partial exclusions.
- Branch 1 is excluded over Q [Q, FINDINGS 208].

## Reproduction

Workstation folder (outside the repository) with Julia 1.10 and an environment containing Nemo and
Groebner.jl (copied from an existing project environment). Single-threaded, one core per job, 32 GB caps.

1. `bash code/run_nodes.sh C1 C2 C3 C4` (four jobs, about 25 minutes each): node values at p1, p2 for nodes 2..20101.
2. `julia --project=env code/post.jl p runs/nodes_p_a.txt runs/nodes_p_b.txt` for p = p1, p2 (writes
   `polys_p.txt`; about 10 minutes).
3. Control: `julia code/ctrl.jl p1 2 5902 ...` and `... 5902 11702 ...`, then `code/post_ctrl.jl`.
4. Comparison: `julia code/nodes.jl 1000003 2 1202 runs/nodes_1000003.txt`, then
   `code/compare_finish.jl 1000003 runs/nodes_1000003.txt <finish runs folder>`.
5. Endpoint orders: `PHI=0.7 julia code/track.jl 512 12000 small/trk 3 4 5 6 7 8 10 12`
   (about 10 minutes per decade), then `python3 code/summarize_track.py data/trk_1e-10.txt`.
6. `code/test_basic.jl` (reflection of the forms, degree-69 test of the prefix circuit).

`code/smallw.jl` (exact fibre over Q at w = 10^-k plus ball arithmetic) worked at w = 1/100 but the Groebner
basis over Q did not finish within 30 minutes at 10^-4, 10^-6, 10^-8; those runs were stopped and replaced by
the tracking. SHA-256 sums of the raw node files and interpolated polynomials (kept on the workstation, not
committed; about 1.5 MB per prime) are in `logs/workstation_data_sha256.txt`.
