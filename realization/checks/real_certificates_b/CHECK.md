# Check B of `realization/real_certificates/NOTES.md` (real-field certificates)

Date: 2026-12-11. Independent checker B, working from the statements. I wrote all code here myself, before reading
the author's programs. I read only the author's logs, and only after my own computations, to compare numbers.
Labels: [P] proved (checked by hand here), [X] exact computation over Q, [N] numerical (mpmath, 100-130 digits;
LPs in float64 with the optimal row rechecked in mpmath).

**Verdict: holds with corrections.** Lemma R, Lemma R' and Corollaries 1-5 are correct [P], and every numerical and
exact test agrees with them. The experiment's claim is confirmed [N]. However, the "23" linear tableaux are only 21
distinct tableaux (see C2). The four (in fact six) SOS identities are exact and correct [X]. Nothing here gives a
stage bound, and I agree with the author's "no". The corrections (C1-C8) concern a wrong justification in Section 1, the
duplicate tableaux, the normalization of the Gordan margins, and several imprecise statements. None of them changes a
conclusion of the notes.

Notation (as in the notes): v(phi) = the forest stage vector, P_phi = t^|phi|/gamma(phi) its polynomial; E^f_k, H_k
(forest vectors with at most k vertices and their combinations with polynomial 0); E_k, F_k, d_k (the same for word
columns); m = p-1-2k; R_m = span{bw : |w| <= m}; Z0 = the stages with weight 0; r = the rank of the defect space on the
stages counted. A *Gordan margin* is max over rho in R_m of min_{i in T} rho_i / max_i |rho_i|, with T = supp F_k;
it is positive exactly when Corollary 5 excludes the tableau.

## 1. Lemma R and Corollaries 1-5

### 1.1 Proofs, read against the statements [P]

- **Lemma R**: correct. c^j o v(phi) o v(psi) = v(chi) for the forest chi = phi + psi + j leaves. Then [chi] has
  1+j+|phi|+|psi| <= p vertices, and 1/gamma([chi]) = int t^(j+|phi|+|psi|) dt / (gamma(phi) gamma(psi)). Remark (iii)
  (the polynomial map is well defined for 2k+1 <= p) is also correct.
- **Cor. 1, 2**: correct. In Cor. 2 the step "V <= m sign changes gives a Q of degree V with Q w_nu of one sign" is
  right, and so is the description of cancelling clusters.
- **Cor. 3**: correct. For x, y in F_k, the sum over S equals the full sum, because outside S either b_i = 0 or x_i
  = y_i = 0. A totally isotropic subspace of a nondegenerate diagonal form has dimension <= min(n+, n-). Minimizing
  over Q gives g_m, and a zero of Q at a node costs one, the same as a wrong sign.
- **Cor. 4**: correct. On E^f_k the form is int Q P_x P_y, which is positive semidefinite with kernel exactly H_k, since
  c^j in E^f_k gives all polynomials of degree <= k. The counting step is: if W carries a form with positive index
  pi and a radical of dimension rho, then the ambient nondegenerate form has n+ >= pi + rho and n- >= rho. The radical
  is totally isotropic inside the orthogonal complement of a positive definite part, so the counting step holds.
- **Lemma R' / Cor. 5**: correct. A adds a root, C adds a leaf, and the polynomial of A v(chi) is J P_chi, so b w
  v(chi) is a tree condition with 1+|w|+|chi| <= p vertices. Gordan's alternative is used only in the direction
  that is needed: a row rho > 0 on supp(x) gives rho^T(x o x) > 0.
- **Top-degree consequences** (end of Section 1): the arithmetic is correct. At (17,28) a method needs at least
  18 - z positive and 9 - z negative weights. At (16,25) it needs at least 15 - z_Q positive and 7 - z_Q negative
  values b_i Q(c_i).

### 1.2 Numerical test on full-order methods (my code `test_full.py`, logs `logs/full_*.log`) [N]

The methods tested were explicit `s19_p12_small` (12,19) and `s25_p14_small` (14,25), and DIRK `s20_p14_smaller`
(14,20), `s26_p16_small` (16,26) and `s29_p17_first` (17,29). For every k with 2 <= k, 2k+1 <= p:

| method | Lemma R: max error over all (j, phi, psi) with j+2max(|phi|,|psi|) <= p-1 | Lemma R' max error | Cor 1-5 |
|---|---|---|---|
| s19_p12 | 8.3e-100 (1812 triples) | 8.3e-100 | all hold |
| s25_p14 | 2.6e-107 (9122) | 2.6e-107 | all hold |
| s20_p14 (95-digit file) | 4.2e-90 (9122) | 4.2e-90 | all hold |
| s26_p16 | 1.5e-107 (49322) | 1.5e-107 | all hold |
| s29_p17 | 1.5e-106 (167663) | 1.5e-106 | all hold |

At every k I also checked the following:
- dim E^f_k - dim H_k = k+1;
- the inertia of diag(b Q(c)) on E^f_k is (k+1, 0, dim H_k) for five Q;
- the isotropy residual is below 1e-85;
- Cor. 2 sign changes hold for the basis vectors and for 5 random vectors of H_k;
- Cor. 3: r <= g_m;
- Cor. 4: over all sign patterns of nonnegative Q for m <= 2, and over a sample of 80-440 polynomials for m >= 3;
- Cor. 5: R_m(x o x) is about 1e-90 to 1e-109. The Gordan LP margin is 0, with an LP dual certificate of residual 0.

H_k = F_k at every k. Smallest Cor. 4 slack: 0 (s20_p14, k=6, Q=t). The author's control statements are reproduced:
low-degree defects lie on Z0, and at the top degree r = 1-3 while d_k = 5-10.

### 1.3 Exact rational methods (`test_exact.py`, logs `logs/exact_*.log`) [X]

I tested 16 methods with rational coefficients: `realization/nonlinear/build/methods/order{8_s11,10,10_s16,11,11_s19,12,13,14}`
and the nonnegative `s7_p5_rational`, `s7_p5_positive_rational`, and `s{13,22,38,60,91,131}_p*_chain_rational`.
Over Q I checked:
- Lemma R: 0 wrong triples out of up to 9122;
- Lemma R': 0 wrong;
- the exact inertia (k+1, 0, dim H_k);
- Cor. 2-4: no failure;
- Cor. 5: for a generic x in H_k with supp x = T, R_m(x o x) = 0 exactly, which is an exact Gordan dual certificate.

Caveat: in all 16 methods H_k lies entirely on Z0 (r = 0), so these exact tests cover only the trivial case of
Cor. 3-5. The nonnegative methods confirm Cor. 2 in its simplest form: with b >= 0 the defects must vanish on the live
stages.

### 1.4 Counterexample search (`cex_search.py`, logs `logs/cex_*.log`, `logs/cexfull_*.log`) [N]

The search used random sign vectors for b (b_i = sigma_i beta_i^2, biased towards few positive weights), solved all
order conditions by float least squares, refined by Newton in mpmath to residual < 1e-95, then ran `test_full.py` on
each solution. It produced 155 full-order tableaux:

| case | solutions | tableaux with r > 0 |
|---|---|---|
| explicit (5,6) | 16 | 16 |
| explicit (5,7) | 40 | 40 |
| explicit (6,8) | 2 (timed out at 2400 s) | 2 |
| explicit (6,7) | 0 (timed out at 2400 s) | — |
| DIRK (5,5) | 4 | 4 |
| implicit (5,3) | 53 | none |
| implicit (6,4) | 40 | none |

So 62 of the 155 have r > 0, the nontrivial case. In the implicit cases H_2 vanished on the live stages, so they only
exercise the trivial case.

Result: no violation of Cor. 2, 3, 4 or 5 in any of the 155 tableaux. Lemma R holds to 3e-96 or better. Cor. 4 is
sharp: 44 of the 62 nontrivial tableaux have slack exactly 0, i.e. exactly k+1+r positive or exactly r negative weights.

## 2. The experiment (Corollaries 4 and 5 on the linear tableaux) [N]

`test_full.py --lin`, logs `logs/lin_*.log`, table by `summarize.py`. All 23 files satisfy every word condition of
length <= p-1 to 1e-98 or better. All have d_3..d_7 = 1,2,3,5,7 (and d_8 = 9 at 28 stages), with F_k supported on
every stage except the first, and Z0 empty.

**C2 (correction).** `fam16_L2_k0.1_0.15.txt` is identical to `lin16_s25_2.txt`, and `fam16_L4_k0.1_0.15.txt` is
identical to `lin16_s25_4.txt` (largest coefficient difference 0). So "4 stored and 19 built" are **21 distinct
tableaux**, not 23.

| tableau(s) | Cor. 2, 3 | Cor. 4, worst slack at top degree (k=7 at p=16; k=8 at p=17) | Gordan margin k=3 (k=4) | violates |
|---|---|---|---|---|
| lin16_s25_4 = fam L4 (.1,.15) | hold | -1 (Q = t+0.1176) | 2.6e-4 (3.3e-6) | both |
| lin16_s25_2 = fam L2 (.1,.15) | hold | -1 (Q = 1-t) | 4.5e-4 (2.6e-7) | both |
| lin17_s28_a | hold | -1 (Q = 1); k=7 also -1 | 9.6e-6 (0) | both |
| lin17_s28_b | hold | -3 (Q = 1); k=7 also -3 | 1.6e-3 (0) | both |
| fam L1, L5, L6, L7, L9, L10, L11, L12 (.1,.15) | hold | -1 to -3 | 2.2e-8 to 1.5e-3 | both |
| fam L3, L8, L13 (.1,.15) | hold | **0** (holds) | 1.7e-4, 7.3e-5, 1.4e-4 | Cor. 5 only |
| fam L1, L2, L3 at (-.3,.5) and (.6,-.2) | hold | -1 to -4 | **0** (|margin| < 3e-11; LP dual residual 0) | Cor. 4 only |

Conclusions:
- Every tableau violates at least one of the two tests. This holds for 23 of 23 files, i.e. for all 21 distinct
  tableaux. Neither test is violated at all of them. **The claim is confirmed.**
- Cor. 4 at k=7 for the family fails at 16 of the 19 files, by 1 to 4, and holds with zero slack at L3, L8, L13, as
  stated. My enumeration of the linear nonnegative Q is complete up to sign pattern, so the three "holds" are not an
  artifact of a short list of Q.
- The six zero Gordan margins come with an LP dual certificate: y >= 0 on T, sum y = 1, B_T^T y = 0 to float
  precision. They are numerical [N], not exact.

**C3 (normalization of the margins).** NOTES says the margins are for rows "normalized to max-entry 1 over all stages",
but it also reports max|rho| on T of 2 to 4, which is impossible under that normalization. My LP computes the largest
possible value of min_T rho / max_all |rho|, and it gives smaller numbers than the table:

| tableau | mine | NOTES |
|---|---|---|
| lin16_s25_4 | 2.6e-4 | 7.2e-4 |
| lin16_s25_2 | 4.5e-4 | 8.2e-4 |
| lin17_s28_a | 9.6e-6 | 2.5e-5 |
| lin17_s28_b | 1.6e-3 | 3.4e-3 |

The signs agree everywhere, so no conclusion changes, but the stated normalization is wrong. Similarly, the smallest
family margin is 2.2e-8 (L10), not 6e-8.

**C4 (minor).** The table column "sign changes of b by node" mixes two conventions. For lin16_s25_4 it gives 15, which
is the count on stages 2-25. Over all stages the count is 17, and the author's own log also gives V = 17.

## 3. The SOS identities (`sos_check.py`, `logs/sos_check.log`) [X]

For each case I took the multipliers h from `logs/sos.log` and `logs/sos2.log` and set sigma := -1 - sum h_i g_i
exactly. I then found a Gram matrix G with z^T G z = sigma and decided PSD by an exact LDL^T factorization.

- **quad1-quad4** (6k^2-15k+10, 2k^2-6k+5, 2k^2-7k+7, 6k^2-13k+8): each is a valid identity, and the LDL^T pivots
  equal the author's exactly. Trivially, the discriminants are -15, -4, -7, -23.
- **signed2, d = 1**: valid. The log does not state the monomial order of h_1. The certificate works with the order
  (1, c2, c1), and with z = (1, c2, c1) it reproduces the author's pivots exactly. With the order (1, c1, c2), sigma
  is not PSD.
- **signed2, d = 2**: valid, with the multiplier monomials in graded order with c2 first. Every other order I tried
  gives a sigma that is negative somewhere. The Gram matrix here is not unique, so I found my own: smallest eigenvalue
  about 5.5 before rounding, parameters rounded to denominators <= 1000, all six exact pivots positive.

**C5 (documentation).** The logs should state the monomial order of the multipliers. Without it the 2-variable
certificates cannot be reproduced from the printed h alone.

## 4. Does any of this give a stage bound?

**No. I agree with the author.**
- Cor. 2-4 depend only on the sign pattern of b by node, on Z0 and on the d_k. My `count_check.py`
  (`logs/count_check.log`) shows that the forced dimensions do not contradict them. Assume F_k is nonzero on all of
  stages 2..s (the worst case), take r as large as the counts allow, and check every nonnegative Q of degree <= 2 by
  sign pattern (a sample for m >= 3):
  - at (16,25), 15 positive and 9 negative weights on stages 2-25, with the negatives isolated, satisfy every
    inequality for k = 3..7;
  - at (17,28), 18 positive and 9 negative satisfy every inequality for k = 3..8.
  In both cases the slack at the top degree is 0.
- Cor. 5 depends on the actual rows. On the sample, each test fails somewhere but neither fails everywhere. Excluding
  the 10-parameter real family would need a proof that the union of the two open "violation" sets covers it. That is a
  semialgebraic statement of the same difficulty as the original question.
- The top-degree counts give necessary sign conditions, for example at least 18 - z positive and 9 - z negative
  weights at (17,28). These are not contradictions, because 27 - 2z <= 28 - z always holds.

**C1 (correction, Section 1 "What these give by counting alone").** The sentence "Corollary 4 needs at least k+1+r
positive and r negative weights, which 24 alternating weights also allow (k = 7: 8+2r <= 24 for r <= 8)" is wrong. A
fully alternating sequence of 24 weights has 12 positive weights, and Cor. 4 at k=7 needs 15. `count_check.py` gives
slack -3 at k=7 and -1 at k=6 for (16,25), and -3 at k=8 for (17,28). The conclusion still holds, but the witness has
to be the 15+/9- pattern with isolated negatives (as Section 3 of NOTES states it), not a fully alternating one.
Section 3's phrase "with alternating signs" should also say "negatives isolated".

## 5. Minor points

- **C6.** The top-degree consequence uses "F_k vanishes at stage 1, c_1 = 0". That needs the first row of A to be zero
  (a_11 = 0). This holds for all the stored DIRK tableaux, but not for a DIRK with a_11 != 0. In that case z_Q must
  count stage 1 too.
- **C7.** Cor. 5 is called "an open (robust) condition". It is open within tableaux whose defect support cannot grow
  under perturbation, for example T = all stages but the first, with the first row of A zero, as here. It should say
  so.
- **C8.** Remark (i): "two 'large' subtrees" is loose. The root's subtrees are the trees of phi, the trees of psi, and
  j leaves.
- The label [J] is used in Section 4 but not defined in the label list.

## 6. Files and runs

- Code: `rklib.py` (trees, forests, stage vectors, rank and sign utilities), `test_full.py`, `test_exact.py`,
  `cex_search.py`, `count_check.py`, `sos_check.py`, `summarize.py`.
- Batch scripts: `launch.sh`, `batch_full.sh`, `batch2.sh`, `batch3.sh`.
- Logs: `logs/`.
- Workstation folder: `~/rk_chk_real_b`. Copies of the methods are in `methods/` and `exact/`, and the 155
  counterexample-search tableaux are in `cex/`. These are not copied here; they can be regenerated with
  `cex_search.py`.
- Every run was single-threaded on core 23, with `ulimit -v` 6 GB, and is finished. Total about 1 hour of CPU. The
  PIDs are in `~/rk_chk_real_b/pids.txt`, and no job is running.
- Rank decisions use eigenvalue thresholds of 1e-80 on Gram matrices. Each log prints the gap. Over all 211 logs, the
  largest "zero" eigenvalue is 6.7e-101 and the smallest "nonzero" one is 1.9e-41, so no decision is ambiguous.
