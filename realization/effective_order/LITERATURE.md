# Literature on effective order: what Butcher (1969) says

**[Correction 2026-12-11, checks `../checks/seff6_a/`, `seff6_b/`; confirmed by the supervisor from the PDF]** The lower bound p <= S_eff(p) is in the literature: Butcher and Sanz-Serna, Appl. Numer. Math. 22 (1996), Section 4, eq. (21), pp. 109-110 (`literature/s0168-9274%2896%2900028-1.pdf`), prove that the tall-tree condition b A^(p-1) 1 = 1/p! is necessary for effective order p (for linear problems effective order and order coincide); for an explicit method with fewer than p stages b A^(p-1) 1 = 0. The statements below that this bound was not found in the literature are superseded. Butcher (1972), Theorem 6.9, p. 95, also lets the processor be replaced by an RK method agreeing with it through order p [Q, check A; whether that method can be explicit was not checked].

**Current status (2026-12-12):** item 3 of "Consequences for our work" below is answered: S_eff(6) = 6, with existence proved by interval arithmetic (FINDINGS 171, 194; `seff6/`).

Checked on 2026-12-09: ../checks/literature_a/CHECK.md; corrections applied.

Written 2026-12-09 by a research agent, from the PDF in `literature/` (not committed). Checked by a second agent (see above).

**Labels.** [Q] stated in the paper, at the location given (printed page numbers). [H] my interpretation or a
consequence I drew. [N] my own exact-arithmetic check (script in a scratch folder, not kept).

**Notation.** S_eff(p) (defined in `README.md`) is the least number of stages of an explicit RK method of effective
order p; S(p) the same for classical order p. Butcher writes a method with s stages as an array a_ij,
i = 0..s, j = 0..s-1, where row s holds the weights (b_j = a_sj) and stages are numbered from 0.

## 1. J. C. Butcher, "The effective order of Runge-Kutta methods"

In: J. Ll. Morris (ed.), *Conference on the Numerical Solution of Differential Equations* (Dundee 1969), Lecture
Notes in Mathematics 109, Springer, 1969, pp. 133-139, doi:10.1007/BFb0060019. Seven scanned pages; OCR is poor, so I
read pp. 135-139 from the page images. The paper has no reference list.

- [Q, p. 133] Opening statement: explicit methods of order p = 1, 2, 3, 4 need at least p stages, and order p >= 5
  needs at least p+1 stages. The paper introduces effective order and announces effective order 5 with 5 stages.
- [Q, pp. 133-134] Products and inverses of methods: ab (s+t stages) is one step of a followed by one step of b;
  a^{-1} has entries a_ij - a_sj (i < s) and -a_sj (i = s). Methods giving identical results for small h are
  identified, which makes a a^{-1} the identity.
- [Q, Definition, p. 134] A method a has *effective order p* if there is a method d such that d a d^{-1} has order p.
- [Q, Theorem, pp. 134-135] If a has effective order p, there are methods b, c such that n+2 steps with b first,
  then a repeated, then c last give the same result as a method of order p; proof with e = d a d^{-1}, b = e d,
  c = d^{-1} e. [H] This is the starting/finishing-method form; the conjugacy form is the one in `README.md`.
- [Q, p. 135] Order 5 needs 17 conditions. He restricts to *restricted methods*: four simplifying conditions on the
  coefficients. As printed: a_{s1} = 0 (the weight of the second stage is zero); stage order 2 for all stages
  except the second (i != 1); a D-type condition sum_i a_si a_ij = a_sj (sum_i a_si - sum_i a_ji) for j != s, which
  excludes no column since the columns are j = 0..s-1; and the cubic condition sum_{i,j} a_si a_ij a_j1 = 0
  (b A a_{.,1} = 0 in matrix form). Products and inverses of restricted methods are restricted. (Reading corrected
  after the check; see CHECK.md, Section 4.)
- [Q, pp. 135-136] Four functions theta_1..theta_4 of a restricted method (weights sum, b c^3, b c^4, and one
  sum belonging to a tree of order 5); a restricted method has order 5 if and only if theta = (1, 1/4, 1/5, 1/15) (p. 136); the
  composition rule for theta(ab) is given explicitly (p. 136).
- [Q, p. 137] Effective order 5 for a restricted method a reduces to three conditions on a, (2)-(4) on p. 137
  (theta_1 = 1, a condition on theta_2, and theta_4 = 1/15), plus a condition on d that fixes theta_3(a). [N, H] The
  theta_2 condition is printed as 1/2 on p. 137 (and in theta_2(ed) on p. 136), but the order-5 vector on p. 136 has
  1/4, and Butcher's own example below has theta_2 = b c^3 = 1/4; so 1/2 is a misprint for 1/4 (the checker derived
  theta_2(a) = 1/4 from the composition rule with theta_1(d) = 0).
- [N, H] **Two further misprints on p. 137** (found by the checker, CHECK.md Section 4): (i) the condition on d is
  printed theta_3(a) = 1/15 + 4 theta_2(d); from p. 136 (theta_3(ed) = 1/5 + theta_3(d) + 4 theta_2(d)) and Butcher's
  own computation theta_2(d) = (1/4)(5/24 - 1/5) = 1/480 at the bottom of p. 137, it should be 1/5 + 4 theta_2(d).
  (ii) In the family, a52 is printed 125(2mu-1)/(75(5mu-2)); with 75 the family is not even consistent (the weights
  sum to (350mu - 139)/(72(5mu - 2)), not 1, which I confirmed), while with denominator 72,
  a52 = 125(2mu-1)/(72(5mu-2)), the checker found that all four restricted conditions hold and
  theta = (1, 1/4, (13 - mu)/60, 1/15) identically in lambda, mu. The example below is unaffected (a52 = 0 at
  mu = 1/2). Use 72 if the family is ever used.
- [Q, p. 137] **Every explicit 5-stage method
  satisfying (2)-(4) belongs to a two-parameter family** given in closed form, with parameters lambda (nonzero) and
  mu (not 0, 2/5, 7/8, 1). [H] "Every" holds within the restricted class; neither I nor the checker verified this
  completeness claim.
- [Q, p. 137] Example lambda = 1/5, mu = 1/2: nonzero entries a10 = 1/5, a21 = 2/5, a30 = 3/16, a32 = 5/16,
  a40 = 1/4, a42 = -5/4, a43 = 2, weights 1/6, 0, 0, 2/3, 1/6.
- [Q, p. 138] Starting and finishing methods b, c (five stages each, two free parameters alpha, beta, chosen as
  1/3200 and -1/600) are given. Butcher states that a has classical order 4 and b, c have order 3.
- [N] I checked the example a in exact arithmetic: classical order exactly 4 (all 8 conditions through order 4
  hold, 5 of the 9 order-5 conditions fail), nodes c = (0, 1/5, 2/5, 1/2, 1), b c^3 = 1/4, b c^4 = 5/24 (Butcher's
  value theta_3(a) = 5/24, p. 137), and b (c .* (A c^2)) = 1/15 (my reading of theta_4). I did not check effective order 5 itself (that needs the conjugating d).
- [Q, p. 139] The modified solution gets a name (the "Butchered solution"); the result behaves like a fifth-order
  method as h -> 0.

**What the paper does not contain** [H]:
- No statement of the lower bound p <= S_eff(p). The paper never argues that 5 stages are necessary for effective
  order 5; that follows from the stability-function argument of `../connections/NOTES.md`, Proposition 2.
- Nothing about effective order 6 or higher, and no general count of effective-order conditions.
- No references, so no "later work" can be traced from it.

## 2. Butcher's book (already in the project; for comparison)

J. C. Butcher, *Numerical Methods for Ordinary Differential Equations*, 3rd ed., Wiley, 2016 (`literature/`).

- [Q, Subsection 388] Effective order as conjugacy (388a): beta alpha beta^{-1} agrees with the exact flow to order p.
  Lemma 388A: one may assume beta(tau) = 0 for the one-node tree. Table 388(I): effective order conditions for trees
  through order 5. He says he uses the interpretation to find conditions for effective orders up to 5.
- [Q, Subsection 388, "Deriving an effective order five method using simplifying assumptions"] An explicit method
  with s = 5 and effective order 5, derived with C(2)- and D(1)-type assumptions (tableau (388e), as already cited
  in NOTES). Also an effective-order-4 method with convenient stepsize change.
- [H] I found no statement about effective order 6 or higher, and no lower bound, in Subsections 365, 388 or 453
  (searched the text for "effective order").

## Answers to question B

- Definitions: as above (Butcher 1969, p. 134; Butcher 2016, (388a)).
- Least number of stages: effective order 5 with 5 stages is constructed (1969, p. 137; 2016, (388e)). Together with
  p <= S_eff(p) (ours, NOTES Proposition 2) this gives S_eff(5) = 5. For effective order 6 or higher: not found in
  these papers.
- The lower bound p <= S_eff(p) is not stated in Butcher 1969 [H]; its classical analog (p stages for order p) is
  stated on p. 133 without proof.

## Consequences for our work

1. The lower bound p <= S_eff(p) and every result for effective order >= 6 should be treated as ours until a later
   paper is found that states them (see the list below; Butcher and Sanz-Serna 1996 counts effective-order
   conditions and is the most likely place for anything on stage numbers).
2. Butcher's 1969 construction works inside a class of methods with simplifying assumptions (restricted methods).
   For a search at effective order 6 with 6 or 7 stages, the analogous approach is: impose C(2)-type assumptions,
   reduce the order-6 conditions to a few invariants under conjugation by restricted d, then solve. [H]
3. Quick test worth doing [H]: does S_eff(6) = 6? The stability function forces b A^{k-1} 1 = 1/k! for k <= 6, so at
   least 6 stages; whether 6 suffice is open (the 1969 paper shows the analogous statement at order 5).

## Further papers worth getting

- J. C. Butcher, J. M. Sanz-Serna, *The number of conditions for a Runge-Kutta method to have effective order p*,
  Appl. Numer. Math. 22 (1996) 103-111, doi:10.1016/S0168-9274(96)00028-1 (Crossref). Counts the effective-order
  conditions for general p; relevant to whether S_eff(p) can grow like p.
- J. C. Butcher, *An algebraic theory of integration methods*, Math. Comp. 26 (1972) 79-106,
  doi:10.1090/S0025-5718-1972-0305608-0 (already in NOTES; group setting of effective order).
- J. C. Butcher, P. Chartier, *The effective order of singly-implicit Runge-Kutta methods*, Numer. Algorithms 20
  (1999) 269-284, doi:10.1023/A:1019176422613 (Crossref). Implicit methods; lower priority.
- S. Blanes, F. Casas, J. Ros, *Symplectic integration with processing: a general study*, SIAM J. Sci. Comput. 21
  (1999) 711-727, doi:10.1137/S1064827598332497 (Crossref). Processing (= effective order) for splitting and RKN
  methods; may contain counts of conditions or of stages for processed methods (not seen).
