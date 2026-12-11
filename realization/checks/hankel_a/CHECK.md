# Check A of `realization/effective_order/hankel/NOTES.md`

Date: 2026-12-11. Independent checker A (one AI agent). Not peer reviewed. I did not edit the checked files.
Focus (as assigned): every statement labeled [P], and the status of the main conclusion. Notation as in the NOTES:
words u, v in the letters A, C; t_w = caterpillar of the column w1; gamma = gamma_beta = beta*e*beta^(-1);
r_{a,a'}(j,k) and W as in NOTES Section 4; F'_l, E_l as in NOTES Section 5; S_n = the D(1..n) stratum.
Labels: [P] proved, [X] exact over Q, [M] modulo a prime, [N] numerical, [Q] quoted, [H] heuristic.

## Verdict

**Holds with corrections.** All five [P] items are correct in substance, and I reproduced or strengthened the
computations behind them. Three corrections are needed:

1. Lemma W is false as stated for a general gamma. It needs a + a' <= s, which holds automatically for gamma_beta.
   So no number in the NOTES changes.
2. Section 5 says "S_{p-5} contains S_2". It is the other way round: S_{p-5} is contained in S_2.
3. The main conclusion (Summary item 6, Section 5 "The rank side is exhausted") claims more than was shown. What is
   shown, now exactly, is that **the window bound W** cannot prove S_eff^lin(p) > p. That it holds for every argument
   that uses "rank profiles combined with the support structure of explicit tableaux" is not shown. In fact the
   classical stage bounds come from arguments of that kind (stage 2 and the last stage, lem:growth and lem:end).

Minor points: label upgrades (items 1 and 2 below), "W = p on the whole stratum" should be "at generic points"
(item 6), and "[P given M]" for generic beta (item 6).

## Item by item

### 1. Coordinates on the orbit (Section 1; Summary 1) — holds

- **Quotations [Q], checked against the PDF** (`literature/s0168-9274%2896%2900028-1.pdf`). All are accurate:
  - Table 1 (p. 106): e_p = 1, 2, 3, 5, 10, 21, 49, 116, 287, 720.
  - Theorem 1 (p. 108), with F_n = trees whose root has a terminal child, S_n = the rest, F_1 = F_2 = empty. "For
    any choice of c(t), t in F_n, n = 1..p and d(tau)", eq. (14) determines c on S_n and d on orders 2..p-1. The
    proof (pp. 108-109) solves a triangular system, ordered by the number of children of the root.
  - Corollary 1 (p. 109): e_p = u_p + 1 for p > 1, after the normalization d(tau) = 0.
  - p. 109: the sentence on "as many independent equations on the tableau coefficients" is stated without proof.
  - Section 4 (pp. 109-110): the tall-tree condition is necessary, because for linear constant-coefficient problems
    the B-series of the method and of the processor commute.
  - pp. 110-111: symplectic count, "it is possible to prove", no proof.
  - Nothing on stage numbers. In B-SS's notation (cd) means that d acts first; the NOTES use the opposite order of
    factors, which is consistent with the NOTES' own conventions.
- **Caterpillar case [P, X].** On caterpillars, F_n is exactly the set of t_w with w starting with C (2^(n-3) trees
  at order n >= 3). The linear part of gamma_beta on order n in beta of order n-1 is -N on the C-leading rows. Here
  N(t,u) is the number of leaves of t whose removal gives u: with beta(.) = 0, beta of order n-1 meets only one
  vertex. I checked that the Jacobian of `catlib.conjugate` at beta = 0 equals -N at n = 6 [X]. Removing a leaf from
  a caterpillar gives a caterpillar, so B-SS's ordering by root degree makes this block triangular with nonzero
  diagonal (diagonal entry = 1 + the number of root leaves of t'). The B-SS proof therefore restricts verbatim, and
  the statement holds for every p [P]. Exact rank of N: full for orders 3..12 [X] (`check_hankel.py B`). I also
  reran `free_coords.py 10`: full rank at orders 3..10 [X], as stated.
- `catlib.conjugate` was checked against the definition itself, independently of catlib's product and inverse. On
  all 128 caterpillars of order <= 8, with random rational beta (also nonzero at order p, where it must cancel), it
  satisfies (gamma*beta)(t) = (beta*e)(t), with the product taken from `effective_order/trees.py` (general trees)
  [X] (part A). Tall-tree values are 1/(m+1)! [X].

### 2. Smallest profile r(j,k) >= min(j,k) + 1 (Section 2; Summary 3) — holds; the [X] part can be replaced by a proof

- The block for rows b A^i and columns A^m 1 (i, m <= q) is (gamma(t_{A^(i+m)})) = (1/(i+m+1)!), by invariance of
  tall-tree values (B-SS Section 4 [Q], confirmed [X] above).
- **Nonsingular for every q [P]:** 1/(i+m+1)! = <(1-t)^i/i!, t^m/m!> with <f,g> = int_0^1 f g. So the block is the
  Gram matrix of two bases of the polynomials of degree <= q under a positive definite inner product, hence
  nonsingular. This is the same fact as in the proof of lem:sep. The NOTES' restriction "q <= 9, enough for
  p <= 19" is therefore unnecessary. Exact check q <= 20 [X] (part C).
- Equality at beta = 0: r(j,k) <= min(j,k) + 1 because e(t_{uv}) = <P_u, Q_v> with deg P_u <= |u| and
  deg Q_v <= |v| [P]. Exact check of the whole classical profile for p = 5..10 by an independent method (row and
  column polynomials, not catlib) [X] (part D).

### 3. Lemma W: s >= W(gamma) (Section 4; Summary 5) — holds with correction 1

- **Vanishing claims: correct [P].**
  - Rows: x A has support in 1..m-1 if x has support in 1..m, and C keeps supports. So b u vanishes on the last #A(u)
    stages.
  - Columns: c = A1 has c_1 = 0. A x has support in m+1..s if x has support in m..s. So v1 (v written with last
    letter A) vanishes on the first #A(v) stages.
  - The window a'+1..s-a has s - a - a' stages. Confirmed directly on 400 random explicit tableaux over F_2, F_3,
    F_5, F_7 and F_(2^61-1), sparse and dense, s = 1..7: no failure (part E).
- **Window count: correct when w = s - a - a' >= 0.** In K^w we have dim X >= r(j1,k) and dim Y >= r(j,k1), and
  the pairing Y x X has rank r(j,k). The rows of Y that annihilate X form a space of dimension
  dim Y - r(j,k) <= w - dim X. (j1 >= j and k1 >= k are not even needed.)
- **Correction 1 (the gap).** If a + a' > s, all three blocks vanish for the tableau, and the formula gives
  W >= a + a' > s. The lemma is stated for any gamma realized by the tableau, with "integers a, a' >= 0", and is
  then false:
  - Counterexample [X]: s = 1, A = (0), b = (1), p = 4. This realizes its own gamma (1, 0, 0, ...) on caterpillars
    through order 4. The tuple (a, a', j, k, j1, k1) = (0, 3, 0, 3, 0, 3) gives W = 3 > 1.
  - Among 400 random tableaux (with p > s allowed), 186 have W > s. Every one has a + a' > s at the maximizer
    (part E).
  - With the restriction a + a' <= s added: 0 violations in 300 further random tableaux over small and large fields
    (part E2) [X/M].

  **Fix:** add "a + a' <= s" to the lemma. For gamma = gamma_beta this holds automatically for every tuple that
  `tri_bound.window_bound` uses, since the code takes j >= a and k >= a'. The block then contains the entry
  b A^(a+a') 1 = gamma(t_{A^(a+a')}) = 1/(a+a'+1)! != 0, and b A^m 1 = 0 for m >= s. So a + a' <= s - 1.
  Hence every W value in the NOTES (Section 4 table, stored methods) is a valid lower bound, and the sentence
  "s >= W(gamma_beta) for every method of effective order p" is correct.
- Reproduced:
  - W on the strata with another prime (10^9+7) and another seed: generic/H/S_2 at p = 7: 9/9/7; H/S_2/S_3 at
    p = 8: 10/10/8; S_4 at p = 9: 9 [M].
  - W on two stored p = 7 methods: 7 for the (7,7) linear method, 8 for the (7,8) method [N].

### 4. Generalized growth lemma (Section 5) — holds

Line by line:
- F'_l is contained in F'_(l+1), and A F'_l, C F'_l lie in F'_(l+1). Prefixing a row u by A or C lengthens it by
  one, which fits the shorter row range.
- dim E_l = r(p-1-l, l) + dim F'_l (rank plus nullity of x -> (b u x)); F'_l is the image of the formal kernel.
- If F'_j = F'_(j+1) = U with j <= p-2, then U is A- and C-invariant and killed by b (|u| = 0 <= p-2-j), hence by
  every b w. So U lies in the annihilator of the row span, which is 0 by the row part of lem:min.
- The lem:min reduction uses only A eta = C eta and the values b w eta, not their exact-flow values, so it applies to
  minimal realizations of gamma_beta. Hence dim F'_l >= l - j + 1 for j <= l <= p-1.
- The stage-1/stage-2 remarks are also correct:
  - c_2 != 0 and eta_2 != 0, else the columns at stages 1, 2 span at most one dimension.
  - (v eta)_2 is nonzero only for v = C^(m-1) A, where it equals c_2^m eta_2 (using a_21 eta_1 = c_2 eta_2).
  - So a formal kernel element whose polynomial has no nonzero root at c_2 (or whose lambda_empty != 0) is not an
    actual relation.
- The count "s >= r(p-1-l,l) + dim F'_l + r(k,p-1-k) + dim F^_k - r(k,l)" needs k + l <= p - 1 (implicit), and
  holds with n (minimal) in place of s.

Tests [X mod 2^61-1] (part F), on 200 random explicit tableaux with p = 3..8:
- dim E_l = r + dim F'_l, the inclusions and the A/C-invariance: all 1,110 (tableau, l) cases OK.
- Strict growth whenever F'_j != 0 and the row span is full: tested on 65 tableaux, no stall.
- Positive control: a tableau with a b-invisible last stage (non-minimal) stalls (dims 0, 0, 1, 1, 1, 2). The
  minimality hypothesis is needed.

### 5. D(1) and D(2) as tableau identities imply b_s a_(s,s-1) = 0 (Section 5) — holds

- The hand proof is correct. Column s gives b_s(1 - c_s) = 0. In column s-1 only i = s contributes, so
  b_s a = b_(s-1)(1 - c_(s-1)) and b_s c_s a = b_(s-1)(1 - c_(s-1)^2)/2. Then b_(s-1)(1 - c_(s-1))^2 = 0.
- Hence the stability polynomial has degree < s, so b A^(s-1) 1 = 0 != 1/s!, and the effective order is <= s - 1.
  This uses the tall-tree condition, B-SS Section 4 [Q].
- Symbolic certificate (part G, sympy) for s = 3, 4, 5 [X]:
  - b_(s-1)(1 - c_(s-1))^2 / 2 = E2 - E1 - a_(s,s-1) E1s;
  - (b_s a_(s,s-1))^2 = E1 (b_s a_(s,s-1) + b_(s-1)(1 - c_(s-1))) + 2 b_(s-1) (E2 - E1 - a_(s,s-1) E1s).

  Here E1s, E1, E2 are the D(1) column-s equation and the D(1), D(2) column-(s-1) equations. So b_s a_(s,s-1) lies
  in the radical of the D(1), D(2) ideal.
- The follow-up remark for s = p checks out. The S_2 relations on alpha through order p are D(1) on columns
  |w| <= p-2 and D(2) on columns |w| <= p-3 (2 b C A w1 + b C^2 w1 - b w1 = 0). If those columns span K^p, both
  hold as tableau identities. The remark is correctly labeled [H] where it applies this to the strata.
- **Correction 2:** "S_{p-5} contains S_2" should read "S_{p-5} is contained in S_2". The S_n are cut out by
  D(1..n), so they decrease with n; the dimensions in the table, 7 > 3 > 1 at p = 7, confirm this. The intended
  argument (D(2) holds on S_{p-5}) needs the corrected direction.

### 6. Main conclusion and its status — correction 3

- **What is now shown exactly:**
  - W(gamma_beta) >= p for every beta [P]: the tuple (0, p-1, 0, p-1, 0, p-1) gives (p - 1) + 1, i.e. the
    stability bound.
  - W(e) = p exactly over Q for p = 5..10 [X] (part D, independent rank method).
  - At one exact rational point of S_{p-5}, W = p for p = 7, 8, 9 [X] (`exact_stratum_W.py`). The stratum
    dimensions are 7, 7, 7, computed as nullspaces over Q [X].

  Since gamma = e is not realizable with p stages for p >= 5 (classical S^lin(p) > p, `short_proofs.tex`), the
  bound W cannot prove S_eff^lin(p) > p for p = 5..10 [P given X]. This is stronger than the [M] support in the
  NOTES.
- **What is overstated.** Summary item 6 has no label, and it says that rank profiles "alone or combined with the
  support structure of explicit tableaux" cannot prove the bound. Section 5 says "The rank side is exhausted
  [P, M]". Both should be restricted to bounds of the form of Lemma W (or labeled [H] beyond that family). The
  classical arguments that exclude beta = 0 at s = p (lem:growth, lem:end) are also rank-plus-support arguments:
  nonvanishing at stage 2 and the last stage e_n. The NOTES' own Section 5 says this. A suggested wording: "The
  window bound W cannot prove S_eff^lin(p) > p for p = 7, 8, 9: W(e) = p, and W = p at points of the S_{p-5}
  strata [P given X]; other uses of ranks and supports, such as the growth arguments of Section 5, are not covered."
- **"W = p on the whole S_{p-5} stratum"** is supported at random points and at one exact point per p. W is a
  difference of ranks, so it can be larger at special points. Say "at generic points".
- **"For generic beta ... at least 9, 16, 18 stages [P given M]":** one random point modulo a prime gives the
  generic ranks only with high probability. Moreover W involves -r(j,k), so a specialization can move W either way.
  [M] (random point) is the accurate label. The conclusion itself is plausible and was reproduced with a second
  prime and seed.

## Files (this folder)

- `check_hankel.py` (parts A-G, described above; `python3 check_hankel.py all`, a few seconds on the laptop). It
  imports `catlib.py`, `tri_bound.py`, `profiles.py`, `classical_locus.py` from the folder under check (as objects
  under test) and `trees.py` from `effective_order/`. Log: `run_all.log`.
- `exact_stratum_W.py <p> <n> [seed]`: W and the profile at an exact rational point of S_n. Log:
  `exact_stratum_W.log`.
- No workstation jobs were run (cores 3 and 5 unused). No methods were found, so there is no `methods/` folder.

## Recommendation

Commit the NOTES after corrections 1-3 (and, optionally, the label upgrades: [P] for the free-coordinate statement
for all p, [P] for the nonsingular stability block, [X] for W = p at beta = 0 and at points of S_{p-5}).
