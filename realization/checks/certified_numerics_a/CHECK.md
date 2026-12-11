# Check A of `realization/certified_numerics/NOTES.md` (certified numerics for finite exclusion steps)

Checker A, 2026-12-11. Independent of the author and of checker B. Labels: [P] proved (here, by hand),
[X] exact over Q, [M] modulo a prime, [N] numerical, [H] hypothesis. Computations on the workstation, core 31,
folder `~/rk_chk_cn_a` (copies of the author's scripts, compared byte for byte with `~/rk_certnum/scripts`:
identical; the author's folder was only read). Julia ran with its own depot `~/rk_chk_cn_a/depot` stacked in
front of the author's (read-only use of the installed packages). Logs and my scripts are in this folder.

**Verdict: holds with corrections.** Lemma 1, Corollaries 2, 3, 3' and the multiprojective version are
correct. The calibration (Section 3) reproduces exactly, and I confirmed it also by a direct computation over
Q. The branch-1 structure claims (Section 4.1) reproduce at a second prime. One of the three counterexamples
(Rabinowitsch) is stated wrongly; its conclusion stands for a different reason. The other corrections are
small (a missing log, a misleading code comment, citation details).

## 1. Lemma 1 [P]: checked line by line, correct

Setting: S = Z[x_0..x_n], J = <F_1..F_r> with F_i homogeneous of degree e_i, M = S_d / J_d.

1. *J_d is the Z-span of {s F_i : s a monomial of degree d - e_i}.* An element of J is sum g_i F_i with
   g_i in S. Its degree-d component is sum (g_i)_{d-e_i} F_i because the F_i are homogeneous. Correct. This
   is where homogeneity is used, and the NOTES use it implicitly.
2. *M is finitely generated.* S_d is free of finite rank, so M is a quotient of a free module of finite rank. Correct.
3. *M (x) Q = (Q[x]/J_Q)_d.* Q is flat over Z, so J_d (x) Q -> S_d (x) Q is injective. Its image is the
   Q-span of J_d, which is (J_Q)_d by step 1 applied over Q. Correct.
4. *M (x) F_p = (F_p[x]/J_p)_d.* Right exactness gives M (x) F_p = S_d (x) F_p / image(J_d (x) F_p). The
   image is the F_p-span of the reductions of the s F_i, which is (J_p)_d by step 1 over F_p. This holds also
   when some F_i vanishes modulo p, or when its top form does. Correct.
5. *Torsion.* M = Z^a (+) (+)_k Z/n_k with n_k > 1 (structure theorem). Z/n (x) Q = 0, and Z/n (x) F_p is
   F_p if p | n and 0 otherwise. So dim_Q = a and dim_{F_p} = a + #{k : p | n_k} >= a. Correct, for every p.
   Torsion can only raise the F_p side, never lower it.

The NOTES write the J_p step as "sum_i image(S_{d - deg F_i}) F_i mod p". This is fine. It needs deg F_i to
be the degree over Z, which it is.

## 2. Corollaries 2, 3, 3' and the multiprojective version [P]: correct

- **Corollary 2.** For d large, H_{J_p}(d) equals the Hilbert polynomial of X_p, which is the constant deg X_p
  (0 if X_p is empty). Lemma 1 gives H_{J_Q}(d) <= deg X_p for all large d. So the Hilbert polynomial of X_0
  is bounded, hence constant, so dim X_0 <= 0 and deg X_0 = c <= deg X_p. Hilbert functions do not change
  under field extension (Q -> C, F_p -> algebraic closure). For a finite scheme over an algebraically closed
  field, the constant Hilbert polynomial is the sum of the local lengths. Correct. "Hartshorne I.7" is the
  right place (Theorem I.7.5).
- **Affine paragraph.** Dehomogenizing the generators F_i gives the f_i, so the chart x_0 != 0 of X_0
  (and of X_p) is the affine scheme of f (of f mod p), with the same local rings. If X_p has no point at
  infinity, then deg X_p = dim F_p[x]/<f mod p>. Correct.
- **Corollary 3.** Each Krawczyk box contains a zero of the exact chart polynomials. That zero is a point of
  X_0 with mu >= 1, and disjoint boxes give distinct points. D of them use up the bound. Correct.
  Regularity is not needed for the counting; it only comes with the certificate.
- **Corollary 3'.** Correct, provided the known points lie outside every certified box or in another chart.
  "Distinct from the boxes" in the NOTES should be read that way. *Multiplicity over Q versus C:* let P be a
  Q-rational point. Then O_{X_0 x C, P} = O_{X_0,P} (x)_Q C is local with residue field C, and dim_C of it
  equals dim_Q O_{X_0,P}. So the length that Singular computes over Q in a local ordering (`ds`, vdim at the
  origin after translation) is mu(P) as defined in Section 0. This is handled correctly in both uses (II
  alpha: (0,0,0) of the chart u -> 1/u; kind B branch 1: the origin of the chart (1/k, 1/s)).
  *Caution for Section 4.1 (i) and Section 6 item 2 (future work).* At a closed point over Q with residue
  field K of degree e (an orbit of e conjugate points), dim_Q of the local ring is e * mu, which is the total
  over the orbit. Either compute over K at one geometric point, or divide by e. The NOTES do not say which
  they intend.
- **Multiprojective version.** Apply Lemma 1 to the diagonal pieces S_(t,...,t) / J_(t,...,t). These are
  finitely generated Z-modules. Step 1 holds for multihomogeneous generators, so J_(t..t) mod p = (J_p)_(t..t).
  The diagonal subring of K[x]/J is generated in degree 1. It is a quotient of the Segre coordinate ring, and
  its Proj is the multiprojective scheme. So for t large its Hilbert function is the sum of the local lengths.
  Correct.
- **Chart formula of `degmulti.py`.** Chart C_T has finite coordinates outside T. I_T : <x'_i, i in T>^inf
  removes exactly the points at which all x'_i (i in T) vanish, and for a zero-dimensional ideal the primary
  components at distinct points are independent. So vdim(I_T) - vdim(saturation) is the sum of mu over the
  points with exactly the unknowns of T at infinity. The 2^n charts cover (P^1)^n. Correct. The code
  homogenizes each polynomial in each unknown with its own degree over Q (sympy `degree_list` before
  reduction modulo p), as the lemma requires. `certlib.jl` `reverse_vars` and `chart_sing.py` use the same
  convention.

## 3. Counterexamples (Section 1, "What does NOT give a bound")

Script `ce.sing`, log `logs/job2.log` (first part).

- *Affine degree.* f = 7x - 1: the affine system modulo 7 is <1> (degree 0). X_7 = V(h) = {(x:h) = (1:0)},
  cone dimension 1, degree 1. **Confirmed.**
- *Saturation modulo p.* f = x(x-7), m = x: over Q, I : x^inf = <x - 7> (vdim 1). Modulo 7 it is <1> (vdim 0).
  **Confirmed.** The explanation in the NOTES (the reduction of the saturated ideal is not the saturation of
  the reduction) is right.
- *Rabinowitsch variable.* **The statement is wrong as written.** The NOTES say that the equation T m_top(x) = 0
  at x_0 = 0 is satisfied "in general by a positive-dimensional set at infinity. Then X_p is infinite and
  Corollary 2 says nothing." Tests modulo 536870909, homogenized in P^{n+1} with h:
  - (c1) f = x - 2, m = x: cone dimension 1 (X_p finite), deg X_p = 2 = 1 affine zero + the point
    (x:T:h) = (0:1:0) with local length 1.
  - (c2) f = (x^2+y^2-5, xy-2), m = x - y: X_p finite, deg 8, affine vdim 4.
  - (c4) f = (xy-1, x-2), m = y: X_p finite, deg 4.
  - (c3) f = (xy-1, x-2), m = x: cone dimension 2, a curve at infinity.

  So X_p is infinite only in special cases: f has zeros at infinity at which m_top also vanishes (c3).
  Generically it is finite. What is true in general [P]: if every f_i and m has positive degree, the point
  x_0 = 0, x = 0, T = 1 is always a zero of the homogenized system. It lies at infinity, so Krawczyk in the
  affine chart cannot certify it, and it absorbs the excess degree. So Corollary 3 can never close the
  count; only Corollary 3' with its exact local multiplicity could. The NOTES' conclusion (build the
  nonvanishing conditions into the formulation in another way) still holds, but the reason should be
  corrected. Also, the NOTES say "Tests of these statements on small examples: Section 2", but Section 2 has
  no Rabinowitsch test (t1-t6 do not include one).

## 4. Calibration (Section 3): reproduced, and confirmed over Q

Script `job1.sh`, log `logs/job1.log`, run with the author's scripts.

1. *Systems.* `kindA_sys2.py` regenerated `kindA2_{Ia,IIa,Ib,IIb}.sys` byte-identical to the author's. The kind B
   equations agree with `../one_more/order16_30b/kindB.py` and its log. c is the cubic, c_s = dc/ds, and
   w9main and w8main are the main factors of w9 and w8 in `logs/kindB.log` there.
2. *Degrees in (P^1)^n* (`degmulti.py`), at 536870909, 2147483647 and **characteristic 0**:

   | system | p = 536870909 | p = 2^31-1 | over Q [X] | NOTES |
   |---|---|---|---|---|
   | I alpha | 3 (all affine) | 3 | 3 | 3 |
   | II alpha | 15 (12 affine, 3 at u = inf) | 15 | 15 | 15 |
   | kind B br 1 | 5 (4 affine, 1 at (inf,inf)) | 5 | 5 | 5 |
   | kind B br 2 | 9 (all affine) | 9 | 9 | 9 |

   Over Q the closure is finite of the same degree. So for these small systems the count is also exact [X],
   without the lemma.
3. *Exact local multiplicities over Q* (`chart_sing.py` + the author's tails):
   - II alpha, origin of the chart u -> 1/u: local length **3** (ordering `ds`). I + <u> in that chart has a
     single point, (be, a, u') = (0,0,0) (vdim 1). So the 3 points at infinity modulo p are this one point with
     multiplicity 3, and 12 + 3 = 15.
   - Kind B br 1, origin of the chart (1/k, 1/s): local length **1**, and 4 + 1 = 5.

   The NOTES table cites the II alpha value as [X], but **no log of it is in `logs/`**. `calibB_and_loc.log`
   contains only the kind B value. My log has it.
4. *Certification reruns* (solve_cert.jl, 256 bits, new random seeds):

   | run | paths | certified / failed | disjoint | extras |
   |---|---|---|---|---|
   | I alpha (affine) | 3 | 3 / 0 | yes | all 10 extras exclude 0 on all 3 boxes |
   | II alpha (chart u) | 15 | 12 / 1 (the triple point) | yes | all exclude 0 on 12 |
   | II alpha (affine) | 12 | 12 / 0 | yes | all exclude 0 on 12 |
   | kind B br 1 | 4 | 4 / 0 | yes | w9main, k, k-1, s exclude 0 on 4 |
   | kind B br 2 | 9 | 9 / 0 | yes | w8main, k, s exclude 0 on 8; the 9th box has center exactly (0,0) (`cB_br2_points.txt`, line 8), which is an exact zero of (c, w9main) |

   Wall clock 79-82 s per run (about 50 s HC including compilation), peak 1.29-1.48 GB. This matches the NOTES.
   So Corollary 3 (I alpha, kind B br 2) and Corollary 3' (II alpha, kind B br 1) apply as the NOTES state.
5. *Exact cross-check of the exclusions over Q* (`mk_excl.py`, log `logs/job3.log`). For each system,
   I : (nonzero product)^inf + <extra> = <1> over Q for **every** extra. The admissible parts have vdim 3, 12,
   4 and 8, all radical. Kind B br 2 loses one point, (0,0), when saturated by k s (k-1). This is an
   independent exact confirmation [X] of the exclusion statements that the NOTES derive with certified
   numerics.

**Is the calibration meaningful?** For these systems the exact computation over Q is trivial (item 2), so the
calibration tests the pipeline, not a case where the method saves work. That is how the NOTES present it.

## 5. The Krawczyk implementation (`certlib.jl`)

Read line by line. Unit tests: `test_cert.jl`, log `logs/job2.log`.

- *Exact coefficients.* `parse_poly` keeps BigInt coefficients. `evalpoly` converts each one with
  `Acb(c; prec)`. Test 1: for integers of 101-143 bits at prec 64, the result contains the exact value with
  radius 0, so the conversion is exact (`arb_set_fmpz`). Test 2: for x - (2^80+1), the certified box is centered
  exactly at 2^80+1 with radius 1e-65 and excludes 2^80. A Float64-rounded coefficient would have given 2^80.
  HC's coefficients are rounded to Float64, but they are used only for the start points.
- *Parser.* All polynomials and extras of the four calibration files, evaluated exactly at random integer points
  with the Julia parser and with sympy: 114 values, 0 mismatches (`cmp_vals.py`).
- *Inclusion test.* K = xt - Y f(xt) + (I - Y J(B))(B - xt) is computed in Arb rectangles (Acb = Re ball x Im
  ball), and the test is |Re K_i - xt_i| < r and |Im K_i - xt_i| < r using rigorous upper bounds
  (`arb_get_abs_ubound_arf`). This is the Krawczyk test for the real 2n-dimensional form of the system. Two
  facts make it valid. First, the slope matrix int_0^1 J(y + t(z-y)) dt lies in the rectangle hull J(B),
  because B is convex and rectangles are convex. Second, Arb's complex products enclose the real block
  products. The box actually used, B', has half-width r' >= r (the radius r is rounded up by `add_error!`),
  and K is checked against r <= r'. So K is in int(B'): there is a unique zero in B', and it lies in the
  r-box, because the zero is a fixed point of the Krawczyk map. The r-boxes are what `boxes_disjoint` and
  `eval_on_box` use. Consistent. The disjointness comparison keeps a relative margin of 2^-50, much larger
  than the BigFloat rounding at 256 bits or more. Correct.
- *Negative tests.* x^2 - 1 at xt = 0.5: not certified (the box would contain both zeros). (x-1)^2 at 1:
  `inv` throws `SingularException`, so there is no certificate. The script stops there rather than
  continuing, which is acceptable fail-fast behavior, but solve_cert.jl would abort on such a point if Newton
  converged. Two zeros 10^-30 apart: both certified, disjoint boxes.
- **Misleading comment (no effect on soundness).** solve_cert.jl says "deduplicate overlapping (the same zero
  found twice)". Overlapping boxes do not prove that the zeros are the same: each box has a unique zero, but
  the zero of box a need not lie in box b. The code keeps a subset of boxes that is then checked to be pairwise
  disjoint (`bad2`), so "distinct certified zeros" is a valid **lower bound**, which is all that Corollary 3
  needs. It is printed but not asserted. For a completeness claim, the script should stop if `bad2` is
  nonempty. In all calibration runs there was no overlap. The branch-1 run (326 overlapping pairs, 130 kept)
  is only a survey.

## 6. Branch-1 structure (Section 4.1) [M]: spot-checked

The input is the author's `mk_sing.py` with `data/b1_polys.txt` and `lcD.txt`. Both are byte-identical to
`../one_more/order14_24_branches/b1/`. Singular reduces integers of 2^31 and more modulo p correctly; I tested
this with 2^31, 63729769186 and 2^128+1. Log `logs/job2.log` (second part) and `logs/job4.log`.

| claim | p = 536870909 (author's) | p = 268435399 | p = 2^31-1 |
|---|---|---|---|
| deg I_sat = 252 | 252 | 252 | 252 |
| distinct points 221 | 221 (primdecGTZ) | 221 (primdecGTZ) | **221 (Seidenberg radical, `tailB`; an independent algorithm)** |
| eliminant degrees X 161/149, Y 158/140, c 117/97, b 97/97 | - | - | identical |
| b = 6: 2 points of multiplicity 6, X = Y = 1, rank <= 2 | reproduced | 2 rational components, mult 6 each, same conditions | primdec not available (see below) |
| b = 5: 2 points of multiplicity 2, rank 3 | reproduced | 2 components, mult 2 | - |
| e3: 3 points of multiplicity 4 (dXr/dX = dV/dX = 0), rank <= 2 | reproduced | one cubic component, mult 4, same conditions | - |
| e10: 10 points of multiplicity 2, no tested condition, rank 3 | reproduced | split 1 + 3 + 6, mult 2 each, no tested condition, rank 3 | - |
| non-reduced: 17 points, total multiplicity 48 | 17 / 48 | 17 / 48 | - |
| lines {(b,c,Y) = (5,1,1)} x X and (6,1,1) x X are the 1-dim. part of I in Y = c and in lcD = 0; nothing in c = 0, Y = 0 | (author) | reproduced | - |

So the [M] statements of Section 4.1 hold at two further primes, and the distinct-point count holds with a
second algorithm. The e10 orbit splits into 1 + 3 + 6 modulo 268435399. This is consistent with the degree-10 factor
of e(b) over Q (factor degrees 1, 1, 3, 10, 12, 22, 48 [Q]) and with the NOTES' "by degree" attribution, but
it does not prove it. As the NOTES say, the multiplicities in characteristic 0 are not proved by this; it
remains [M].

Notes on running these:
- Singular's `factorize` (used by `primdecGTZ`, `minAssGTZ`) refuses characteristic above 2^29. So
  `tailC`, `tailE` and `tailG` cannot be run at 2^31-1. At that prime `tailG` hit a segmentation fault inside
  `minAssPrimes_i` after the error. It left no process behind. Primes for these scripts must be below 2^29.
- At 2^31-1, the Seidenberg step `tailB` took **1791 s**. NOTES Section 7 says "a few minutes", and the
  author's log `b1_Isat_structure_536870909.log` stops after the eliminant degrees, without the line
  "radical of I_sat: vdim". So the author's log does not show that tailB finished; the 221 in the NOTES rests
  on `tailC`. Minor.

Not checked: Section 4.2 (the 652 and 372 counts, tailD/tailF), the blow-up (4.3, tailH/tailI) and the job
I_drop3. Section 4.3 is labeled [N]/survey, and I only checked its counts against its own log and the
classified-box file: 6 "deg" boxes (5 Y-c, 1 lcD), all with e(b) excluding 0; 19 candidates. Fifteen b-strings
are distinct in Float64 printing, but the code counts 14 distinct values within 1e-30, because b = -10.10207 is
printed with both -0.0i and +0.0i. Consistent.

## 7. Literature (Section 8): all five exist

The NOTES say "from memory, not verified". Web check, 2026-12-11:

- Breiding, Rose, Timme, "Certifying zeros of polynomial systems using interval arithmetic", ACM Trans. Math.
  Software **49** (2023), no. 1, pp. 1-14, DOI 10.1145/3580277 (Crossref); arXiv:2011.05000. Correct as cited
  (the NOTES give no issue or pages).
- Hauenstein, Sottile, "Algorithm 921: alphaCertified: certifying solutions to polynomial systems", ACM Trans.
  Math. Software **38** (2012), no. 4, DOI 10.1145/2331130.2331136. Crossref lists pages 1-20 and no article
  number, so I could **not confirm "article 28"**.
- Rump, "Verification methods: rigorous results using floating-point arithmetic", Acta Numerica **19** (2010)
  287-449, DOI 10.1017/S096249291000005X. Correct.
- D'Andrea, Krick, Sombra, "Heights of varieties in multiprojective spaces and arithmetic Nullstellensätze",
  Ann. Sci. Éc. Norm. Supér. (4) **46** (2013), no. 4, 549-627, DOI 10.24033/asens.2196 (Numdam). Correct.
- Hauenstein, Mourrain, Szanto, "Certifying isolated singular points and their multiplicity structure", ISSAC
  2015, pp. 213-220, DOI 10.1145/2755996.2756645; arXiv:1501.05083. Correct.

I did not need to read any of them for this check: the argument of Section 1 is self-contained, and the
Krawczyk criterion is standard. I did not check what each paper says against how the NOTES use it.

## 8. Corrections to make in the NOTES

1. Section 1, Rabinowitsch: replace "in general by a positive-dimensional set at infinity ... X_p is infinite"
   with the following. The point (x_0, x, T) = (0, 0, 1) is always a zero at infinity, which Corollary 3 cannot
   certify, so the count cannot close without its exact local multiplicity. X_p is infinite only when f has
   zeros at infinity at which m_top vanishes. Also add a test, or remove "Tests ...: Section 2" for this item.
2. Section 3: add the log of the II alpha local multiplicity 3 (`tail_IIa_loc.sing`). It is reproduced here.
3. solve_cert.jl: correct the deduplication comment ("keep a pairwise disjoint subset; lower bound"), and fail
   if `bad2` is nonempty when the run is used for completeness.
4. Corollary 3': say "outside all certified boxes (or in another chart)" instead of "distinct from the boxes".
   For the planned number-field points, say whether mu is computed at one geometric point or as dim_Q (= e * mu).
5. Section 8: the references are now verified (details above). "Article 28" for Hauenstein-Sottile is unconfirmed.

## 9. Files

In this folder:
- `CHECK.md` (this file);
- `job1.sh` (system regeneration, degrees at two primes and over Q, local multiplicities, certification
  reruns), `job2.sh` (counterexamples, unit tests, branch 1 at 2^31-1 and 536870909), `job3.sh` +
  `mk_excl.py` (exact exclusions over Q), `job4.sh` (branch-1 primary decomposition at a second prime below 2^29),
  `ce.sing`, `test_cert.jl`, `cmp_vals.py`;
- `logs/job1.log` ... `logs/job4.log` (Singular's "redefining" warnings removed).

On the workstation: `~/rk_chk_cn_a` (certified points `calib/c*_points.txt`, Singular inputs, raw logs).
All my jobs ran on core 31 under `systemd-run` memory caps of 4-8 GB and have finished.
