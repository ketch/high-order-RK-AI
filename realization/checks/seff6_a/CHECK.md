# Check A of `effective_order/seff6/NOTES.md` (S_eff(6) = 6, S_eff^lin(7) = 7, S_eff^lin(8) <= 9)

Checker A, 2026-12-11. Focus: the mathematics and the formulation. Labels: [P] proved (argument checked or
given here), [X] exact rational computation, [I] interval (ball) arithmetic, FLINT arb through python-flint 0.9.0,
[Q] quoted (location given), [H] judgment.

## Verdict

**Holds with corrections.** The three results (S_eff(6) = 6; S_eff^lin(7) = 7; S_eff^lin(8) <= 9) hold. The
definition matches Butcher and Sanz-Serna (1996), the reduction (Lemmas 1-3, Proposition 4) is correct, the counts
are right, and my own program (own trees, own product formula, own Krawczyk test, nothing imported from the
author) proves existence of a unique zero of the square system in each of the four boxes and finds that every
effective-order condition on every tree through order p contains 0 on each box. The corrections are minor and do
not touch the proof:

1. NOTES Section 1, bullet "d(•) = 0 is used throughout": the processor that shifts d(•) is **e_theta·d**
   (e_theta first, then d), not d·e_theta. Then (e_theta·d)·alpha = e_theta·e·d = e·(e_theta·d). With d·e_theta
   the claim is false: in an exact example (alpha = d0^(-1)·RK4·d0, d0 random rational with d0(•) = 0,
   theta = 2/7) e_theta·d0 satisfies all 8 conditions through order 4 and d0·e_theta fails 3 of them [X,
   `logs/controls.log`, item 6d]. This matches Butcher and Sanz-Serna, p. 109 (X* = X ∘ phi_delta: the flow acts
   first). The remark is not used in the proof (existence with d(•) = 0 is all that is needed).
2. Lemma 2 citation: Butcher (1972), Theorem 7.17 states that L^n is a homogeneous subgroup. The product formula
   for delta is the m = 1 case of the identity displayed in its proof (p. 103), and L^2 = H. Suggested wording:
   "the m = 1 case of the identity in the proof of Butcher (1972), Theorem 7.17, p. 103 (L^2 = H)" instead of
   "the k = 1 case of Theorem 7.17". The formula itself is proved in `../../effective_order/NOTES.md` Lemma 1,
   and I re-derived it (Section 2 below).
3. Nit, Lemma 3 proof, "for p = 2 nothing is needed": for p = 2 the extension still sets d([•]) := 0 (the rule
   d([v]) := -d(v∘•) with v = • gives d([•]) = -d([•])). Harmless; all uses have p >= 6.

Two additions the author may want (not corrections):

- The remark [H] "Butcher (1969) asks for d to be an RK method" can be settled by Butcher (1972), Theorem 6.9
  [Q, p. 95]: for every character alpha and every finite set T_0 of trees there is an element of G_0 (characters of
  RK methods, possibly implicit) that agrees with alpha on T_0. Since E on trees of order <= p involves d only
  on trees of order <= p-1, the real processor d can be replaced by an RK method. I did not check whether
  Theorem 6.9's construction gives an explicit method.
- Butcher and Sanz-Serna (1996), Section 4, eq. (21) (pp. 109-110) state and prove that the tall-tree condition
  c([_(p-1) τ ]_(p-1)) = 1/gamma is necessary for effective order p (for constant-coefficient linear problems the
  B-series of method, processor and flow commute). With b A^(p-1) 1 = 0 for an explicit method with fewer than p
  stages, this gives p <= S_eff(p) at once. `../../effective_order/LITERATURE.md` says this bound is not found in
  the literature; this location should be cited next to `connections/NOTES.md`, Proposition 2.

## 1. Definition and composition order (checklist item 1)

From the PDF (`literature/s0168-9274%2896%2900028-1.pdf`):

- [Q, p. 106, (8)] Effective order >= p means psi ∘ X = X ∘ phi + O(h^(p+1)) (psi the method, X the processor,
  phi the exact flow), from (7) X^(-1) ∘ psi ∘ X = phi + O(h^(p+1)).
- [Q, p. 107] B(c, B(d, y)) = B(cd, y); [Q, p. 110] "we write c d if d acts first and is followed by c".
  The coefficients (9)-(12) and the general rule (13): (cd)(t) = d(t) + sum_z c(z) d^(z)(t) + c(t), z the
  nonempty proper subtrees containing the root, d^(z)(t) a polynomial in d on the pieces left after removing z.
- [Q, p. 107, (14)] (cd)(t) = (de)(t) for |t| <= p, e(t) = 1/gamma(t).

The author's product (1), "a first, then b", sums over root-containing parent-closed vertex sets S with b on the
trunk t|S and a on the hanging pieces; so (cd) = d·c in the author's notation, the left side of (14) is d·alpha
and the right side is e·d. Hence E(t) = (d·alpha)(t) - (e·d)(t), as in NOTES (2) [P]. The B-series
normalization (1/sigma(t), elementary weights as coefficients) is the same as in the paper's (3) [Q, p. 105].

Exact tests with my own product (recursive trunk expansion, not vertex-set enumeration) [X, `logs/controls.log`]:
- item 1: prod(alpha1, alpha2) equals the character of the concatenated tableau [[A1, 0], [1 b1^T, A2]],
  (b1, b2) on all 85 trees of order <= 7, for 3 random rational pairs (3 and 4 stages); the reversed order differs
  on 78 trees (negative control);
- item 1b: prod(d, c) reproduces the paper's (9)-(12) for "cd" with random rational c, d;
- item 2: the group inverse satisfies d·d^(-1) = d^(-1)·d = 1 through order 7.
The equivalence with alpha = d^(-1)·e·d and with the project convention alpha*beta = beta*e (beta = d^(-1)) is
elementary [P].

Linear problems (the project's definition, caterpillar trees): for y' = M(x) y written autonomously the
x-component of f is constant, so every elementary differential of a tree with a vertex having two non-leaf
children contains a second y-derivative of f or an x-derivative applied to a zero x-component, and vanishes; so
E = 0 on caterpillars suffices for order p of the processed method on this class [P]. Trunks and hanging pieces of
a caterpillar are caterpillars, so the restricted conditions are well defined [P; also used by my code, which
evaluates the cat case with arbitrary values on non-caterpillars]. The lower bound S_eff^lin(p) >= p
(NOTES 2.5) is the commuting argument of the paper's Section 4 restricted to chains [P].

## 2. The reduction (checklist item 2)

**Lemma 1** [P]: checked line by line. Phi(v∘•) = C Phi(v) since the new leaf contributes (A 1)_i = c_i;
alpha([v]) + alpha(v∘•) - alpha(v) = b^T (A + C - I) Phi(v) = 0 by D(1). [X, item 6a: random rational D(1)
tableaux, s = 5, 6, all |v| <= 6.]

**Lemma 2** (delta_{chi·psi}(v) = delta_chi(v) + sum over nonempty trunks R of v of chi(P_R) delta_psi(R)) [P]: I
re-derived it. (chi·psi)([v]) = chi([v]) + psi(•) chi(v) + sum_R chi(P_R) psi([R]);
(chi·psi)(v∘•) = chi(v∘•) + sum_R chi(P_R) (chi(•) psi(R) + psi(R∘•)); (chi·psi)(•) = chi(•) + psi(•);
(chi·psi)(v) = chi(v) + sum_R chi(P_R) psi(R). Substituting, everything cancels except the stated right side.
[X, item 6b: random rational characters, all |v| <= 6.] Butcher (1972) p. 103: with m = 1, (7.23) reads
(tau U - tau(alpha) U + U tau)(alpha) = 0, i.e. delta_alpha(U) = 0 (tau U = [U], U tau = U∘•, the 1972 product
"alpha beta" = alpha first, consistent with the 1996 remark on p. 110), so L^2 = H; the displayed identity in the
proof of Theorem 7.17 at m = 1 is delta_{alpha beta}(U) = delta_alpha(U) + delta_beta(Lambda(alpha, U)) with
Lambda(alpha, t) = sum_R alpha(P_R) R by (7.10) [Q, read from the page image; the OCR is poor]. This is Lemma 2;
see correction 2 for the wording. e is in H: 1/gamma([v]) + 1/gamma(v∘•) - 1/gamma(v) =
(1 + n - (n+1))/((n+1) gamma(v)) = 0 for |v| = n [P].

**Lemma 3** [P]: checked. The extension d([v]) := -d(v∘•) for |v| = p-1 defines values on root-degree-1 trees of
order p from root-degree->=2 trees of order p (p >= 3), so it is consistent; it does not change E on orders <= p
(E on order n does not involve d on order n: in d·alpha the order-n value of d appears only for S empty, in e·d
only for S = all, with coefficient 1 in both [P]). Lemma 2 for characters truncated at order p: delta of a product
at |v| <= p-1 uses values on orders <= p only. The two H relations for d·alpha and e·d with
(d·alpha)(•) = (e·d)(•) = 1 subtract to (3). [X, item 6c: exact, alpha from a random D(1) tableau, d in H from
random free values, p = 5, 6, 7: (3) holds for every |v| <= p-1; breaking one relation of d at order p-1 makes
(3) fail for 3, 4, 5 trees (negative control).]

**Proposition 4** [P]: checked. h_extend gives delta_d(•) = 2 d([•]) = 0 and delta_d(v) = 0 for 2 <= |v| <= p-2
(both sides defined, orders <= p-1). Induction: n = 1 is sum b = 1; n = 2 is 2 E([•]) = E(•); for n >= 3 a tree
of root degree >= 2 is in F(p) (orders 3..p), and t = [v] (|v| = n-1 >= 2, so v has root degree >= 1) gives
E(t) = E(v) - E(v∘•) with v∘• of order n and root degree deg(v) + 1 >= 2, hence in F(p), and E(v) = 0 by
induction. Every tree of order <= p is covered. Caterpillars: [v] and v∘• are caterpillars iff v is (the new root
has one child; the new leaf adds no non-leaf child), and Lemma 2 at a caterpillar v uses only trunks of v, which are
caterpillars, so the argument stays inside caterpillars (it does not need d in H off the caterpillars) [P].

## 3. Independent ball-arithmetic evaluation on the boxes (checklist item 3)

`indep.py` (mine; reads only the numbers in `effective_order/seff6/data/*.json`), run on the workstation at
1400 bits, logs `logs/box_*.log`. Trees as canonical parenthesis strings; RK characters by the Phi recursion; the
product by a recursive trunk expansion; d built from the box values by my own H extension (d(•) = 0, d([•]) = 0,
d([v]) = -d(v∘•)), order-p values of d random rationals (and a second random choice). The author's DFREE list is
asserted to equal my F(p-1), the fixed coordinates to be a_ij's, and free + fixed to cover all coordinates.

On the whole box X (midpoints ± 1e-60, fixed coordinates exact rationals) [I]:

| box | trees checked | D(1), sum b contain 0 | E1 = d·alpha - e·d contains 0 on all | max abs E1 | E2 = alpha - d^(-1)·e·d contains 0 on all | b_i exclude 0 | classical order |
|---|---|---|---|---|---|---|---|
| m66_2 | 37 (all, |t| <= 6) | yes | yes | 3.1e-59 | yes | yes | 3 |
| m66_8 | 37 | yes | yes | 3.2e-59 | yes | yes | 3 |
| l77_11 | 64 caterpillars | yes | yes | 6.3e-59 | yes | yes | 3 |
| l89_3 | 128 caterpillars | yes | yes | 1.4e-58 | yes | yes | 3 |

This includes the 16 / 16 / 31 / 63 root-degree-1 trees of order >= 3 that are not in the square system. As in
NOTES Section 3, this is a consistency check: a box of radius 1e-60 cannot by itself prove that those E vanish;
Proposition 4 does.

**Own Krawczyk test** [I]: the square system of NOTES 2.2, built with my code, Jacobian over X by forward-mode
differentiation in balls (my dual-number class), Y = midpoint inverse of the Jacobian at the midpoint,
K - x0 = -Y F(x0) + (I - Y J(X)) [-r, r]^n. It passes on all four boxes (so each box contains exactly one zero of
the system, and it is real):

| box | n | norm(I - Y J(X)) | max abs(K - x0) | author's values (NOTES 2.3) |
|---|---|---|---|---|
| m66_2 | 26 | 9.7e-54 | 9.7e-114 | 9.7e-54, 9.7e-114 |
| m66_8 | 26 | 2.6e-52 | 2.6e-112 | 2.6e-52, 2.6e-112 |
| l77_11 | 39 | 9.8e-53 | 9.8e-113 | 9.8e-53, 9.8e-113 |
| l89_3 | 73 | 2.5e-49 | 2.5e-109 | 2.5e-49, 2.5e-109 |

Controls:
- Positive [X]: RK4 with d = identity: E = 0 through order 4, nonzero on all 9 order-5 trees. alpha =
  d0^(-1)·RK4·d0 with generic d0 (d0(•) != 0): E1 = E2 = 0 through order 4, nonzero at order 5. Butcher's 1969
  5-stage method (tableau as quoted in `effective_order/LITERATURE.md`), exact order-by-order solve for d with
  d(•) = 0: effective order 5 (inconsistent at 6), d on order 4 = {-1/960, -1/480, 1/960, 1/480} as in NOTES
  Section 4 item 4; perturbed (a43 + 1/1000, a41 - 1/1000): inconsistent at order 3.
- Jacobian [I]: central differences (h = 1e-120) agree with the forward-mode Jacobian at the midpoint to 7e-239 or
  better in every entry (needed, because a wrong Jacobian would make Y J(X) close to I anyway).
- Negative [I]: shifting one free a_ij by 1e-50 makes 21/26, 21/26, 33/39, 65/73 equations exclude 0; adding
  1e-40 to one d value makes E1 exclude 0 on 21, 21, 37, 77 trees; Krawczyk on the box shifted by 1e-58 in one
  coordinate fails on all four.

## 4. Counts (checklist item 4) [P, X]

T_n = 1, 1, 2, 4, 9, 20, 48, 115; caterpillars of order n: 2^(n-2) (n >= 2), of which 2^(n-3) have root degree
>= 2 (n >= 3); trees of order n with root degree >= 2: T_n - T_(n-1) [X, item 0 of `logs/controls.log`]. Hence
|F(5)| = 1+2+5 = 8, |F(6)| = 19; caterpillars |F(6)| = 1+2+4+8 = 15, |F(7)| = 31, |F(8)| = 63. The table of NOTES
2.2 is right: (6,6) 15+6+8 = 29 unknowns, 6+1+19 = 26 equations, 3 fixed; (7,7) 21+7+15 = 43, 7+1+31 = 39, 4
fixed; (8,9) 36+9+31 = 76, 9+1+63 = 73, 3 fixed. Each box has exactly these fixed a_ij coordinates and
n = #equations free coordinates (asserted in `indep.py`). After eliminating d, the number of conditions on alpha
inside H is 20 - 8 = 12 = T_6 - T_5 + 1, 32 - 15 = 17 = 2^4 + 1, 64 - 31 = 33 = 2^5 + 1, matching the count in
`effective_order/NOTES.md`. That the fixed coordinates leave a regular square system is proved by the Krawczyk
test itself (K in int X implies every matrix in Y J(X) is nonsingular).

## 5. What I did not check

- The author's `ballc.krawczyk` routine and `run.sh` (I did not rerun them: `cert.py` rewrites `data/` in the
  author's folder). My own Krawczyk test replaces them for the four boxes.
- The 11-stage linear method of effective order 9 (NOTES Section 6; not claimed).
- Whether the effective order is exactly 6 (resp. 7, 8) (not claimed).

## Reproduce

`python3 indep.py controls` (laptop, exact Fractions, seconds). `python indep.py box DATA.json --krawczyk --neg`
needs python-flint (workstation venv), about 2 s per box.
