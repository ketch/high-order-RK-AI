# Independent check of `order8/PROOF.md` (order 8 needs 11 stages; order 2q needs 3q-1 stages)

Date: 2026-12-07. Labels: [P] derived here by hand; [X] computed exactly in characteristic 0; [F] exact over a finite field (evidence, not proof, in characteristic 0);
[M] an exact method reduced modulo a 61-bit prime; [Q] quoted and read.

## 1. Verdict

- **Section 1 (no datum of order 8 with 10 stages): correct.** I re-derived every step and found no gap. No computation is needed.
- **Section 2 (3q-1 stages at order 2q, all q >= 4, all weights, c = A1 not assumed): correct after small fixes.** The compressed text omits one argument that Section 1 supplies only by an
  explicit number (fix 1) and leaves two things to the reader (fixes 2, 3). The full proof is in Sections 3 and 4 below.
- **Corollary (s >= p+3 for p >= 8): correct.**
- Two simplifications, both used below. The case q >= 5 of type (iii) takes one line. **The resultant is not needed:** for q = 4, two linear equations give c and d as rational functions of m, and a quadratic
  equation then is exactly 17m^3 - 5m^2 - 680m - 1600 = 0. So Section 2 also needs no computer algebra.
- **The argument was tested on 10-stage data that exist.** The proof uses characteristic 0 in its last step only through this cubic. When a prime P > m+8 divides the cubic, 10-stage tableaux of order 8 and index m do exist over F_P: I constructed them for
  (m,P) = (2,79), (3,1613), (4,23). On all three, every statement of the proof except the final contradiction holds [F] (Section 5). So no intermediate statement is refuted there, and the last step cannot be omitted.
- Attribution is incomplete: (4) and Step 4 (for mu = 0) are in `writeup/proof/proof.tex` (fix 5).

This is not a formal verification.

## 2. Step table

| Step of PROOF.md | Status | How checked |
|---|---|---|
| Tableau -> datum (change of b_1) | correct; wording (fix 6) | [P] nonempty words vanish at stage 1 |
| Step 0, eigenbasis, restriction and quotient | correct | [P] Lemma 1. Both statements hold for the *same* datum: a datum of smallest size admits neither a proper restriction nor a proper quotient |
| (1) lengths r-1, and 1..r-1 | correct | [P] Lemma 3 |
| (2) and the length budgets | correct | [P] all uses: 3+4 (F'_3 E_4, v on F_4, om = 0, g = 0, vAx), 3+3 (vx), 4+3 (separation), k+0 (growth). None exceeds 7; in Section 2 none exceeds 2q-1 |
| Growth, columns and rows | correct | [P]; [M] also on padded data with both first relations violated |
| dim E_k >= 2k, D(1), s = 10, c_s = 1 | correct | [P] |
| Reflection | correct | [P]; it has the same size, so it is also of smallest size and Step 0 applies |
| Step 2: v, x exist; om, g != 0; (3) | correct | [P] 6 - 5 = 1 in both cases; om = 0 would make v kill E_4, which is everything on stages 1..5 |
| Step 3, (4) and its consequence | correct for every r | [P] Lemma 6; [F] exhaustive |
| Step 4, (5), (6) | correct | [P] Lemma 7; [F] exhaustive |
| Step 4, claim c_4 = c_5 with zero moments or nodes | correct | [P] The split is complete: if no M_k != 0 = M_{k+1} (k = 2,3) and (ii) fails, then M_3 M_4 != 0. X, Z may be 0 and need not be nonzero. The subcase c_4 = c_5 = 0 gives (iii) with c = 0, so M_2 = M_3 = M_4 = 0, and is empty |
| Step 5, degrees, kap(1), lam(0) | correct | [P] |
| Step 5, (i), (ii) excluded; reflected use | correct | [P] <om Jg> = <(J* om) g> is the reflected identity |
| Step 5, "lam also divides Q" | correct | [P] reflected, (t-c')lam is a multiple of Q(1-t) = -Q(t) |
| Step 5, numbers | correct | [P], [X] `poly.py` |
| Section 2: cases (a), (b), (c) | correct; (c) compressed (fix 2) | [P] Section 4, Step 1 |
| Section 2: cut, supports, 2q-3 >= q+1 iff q >= 4 | correct | [P] |
| Section 2: shift mu for the reflected datum | correct; nodes need a definition (fix 3) | [P] Lemmas 2, 7 |
| Section 2: alternatives for general q | correct | [P] Lemma 7; k = q-2 >= 2 is needed in (6) |
| Section 2: "As in Step 5, deg kap = q-2 and kap(1) != 0" | true, argument missing in type (iii) (fix 1) | [P] (G') |
| Section 2: (iii) impossible for q >= 5 | correct | [P] as written, and by a shorter argument; [F] |
| Section 2: Q_m, resultant, modulo 17 | correct | [X] `poly.py` (own Sylvester determinant); [P] the hand version |
| Corollary (peeling) | correct | [P]; [M] all peelings of three methods |
| Section 3 | correct | [P], [M] (Section 6 below) |
| Section 5, table | five of eight rows reproduced exactly by different code; F_7 with q = 4, mu = 1 and the two F_11 rows were not repeated | [F]; parenthesis imprecise (fix 4) |
| Section 6, relaxed Step 4 | consistent | [F] point counts about 1.0 P, 0.95 P, 0.9 P for P = 211, 307, 401; none with th = 0 on both sides. The Singular run over Q was not repeated |
| Quoted: Butcher 1985, p. 530 and Case 0 | accurate | [Q] same cubic; c_4 = c_5, c_6 = c_7 are two zeros of the same orthogonal polynomial (pp. 528-530) |

## 3. Common statements for the papers on orders 8, 9, 10, 11 (with proofs)

These are stated once so that `order8`, `order9` and `order11` can all use them; Section 7 says how.

**Conventions.** K has characteristic 0. J f = int_0^t f. P_k = polynomials of degree <= k. ell_m(f) = int_0^1 (1-t)^m f dt / m!, formally on polynomials, m >= 0 an integer.
"Orthogonal for t^i(1-t)^j" refers to int_0^1 t^i(1-t)^j f h dt.

**(G)** If f in P_k is orthogonal to P_k for t^i(1-t)^j, then f = 0. (The Gram determinant is rational, and positive because the weight is positive on (0,1).)
**(G')** Let k >= 1. The elements of P_k orthogonal to P_{k-1} for t^i(1-t)^j form a line, and a nonzero one has degree exactly k and does not vanish at 0 or at 1.
*Proof.* There are k conditions on k+1 coefficients, so the space is not 0. If a nonzero element had degree < k, or a zero at 0 or at 1, it would be f, tf or (1-t)f with f in P_{k-1}, and f would be orthogonal to P_{k-1} for
t^i(1-t)^j times 1, t or 1-t; so f = 0 by (G). Two independent elements would have a nonzero combination of degree < k. QED

**Definition 1.** A *realization of order p and index m* is (A, C, eta, b) on K^s: A strictly lower triangular, C diagonal, eta a column, b a row, and b w eta = ell_m(w^ 1) for every word w in A, C of length |w| <= p-1
(the empty word included), where w^ replaces A by J and C by multiplication by t. It is *minimal* if no realization of the same p, m over K has smaller size.

**Lemma 1 (minimality).** In a minimal realization the columns w eta (all words) span K^s and the rows b w span its dual.
*Proof.* Let U be a subspace invariant under A and C, and U_r its elements that vanish at stages 1..r-1. C U_r is in U_r, A U_r is in U_{r+1}, dim U_r/U_{r+1} <= 1, and C is diagonalizable on U_r. So U_{r+1} has a C-invariant complement in U_r. The resulting basis of U
consists of eigenvectors of C; ordered by r, A is strictly lower triangular in it. The same holds for K^s/U with the images of the spaces {x : x_1 = ... = x_{r-1} = 0}. Take U = span{w eta}: eta is in U and b restricts to U, so U carries a realization of size dim U, and U = K^s.
Take U = {x : b w x = 0 for all w}: b descends to K^s/U, so K^s/U carries a realization, and U = 0. QED

**Definition 2.** An *opening of shift mu* (mu >= 0 an integer) is (A, D, z) on K^n: A strictly lower triangular, D = diag(d_1,...,d_n), z a column, and the w z (words in A, D) span K^n. Its model is A -> J_mu, J_mu x^i = x^{i+1}/(mu+i+1), and D -> multiplication by x.
S_k = span{(w z, w^ 1) : |w| <= k}; E_k = its first components; F_k = {y : (y,0) in S_k}; f_k = dim F_k. Since (D^i z, x^i) is in S_k for i <= k, dim S_k = k+1+f_k. Every w^ 1 is a multiple of x^{|w|}. A F_k + D F_k is in F_{k+1}, and
 (1) (mu+k+1) A D^k z - D^{k+1} z is in F_{k+1}.
F_1 is spanned by (mu+1)Az - Dz. The opening has *type 1* (eps = 1) if this vector is 0, and *type 0* (eps = 0) otherwise; f_1 = 1 - eps. It is *separated through k* if (0,P) in S_k implies P = 0; then dim E_k = k+1+f_k.

**Lemma 2 (the two openings of a minimal realization).** (A, C, eta) is an opening of shift 0, with x = t (*left*). (A^T, I-C, b^T) with the stages in reversed order is an opening of shift m, with x = 1-t (*right*). The spaces of the right opening are written S'_k, E'_k, F'_k, f'_k;
their vectors are rows and E'_k = span{b w : |w| <= k}. For (v,f) in S'_k and (y,P) in S_l with k+l <= p-1,
 (2) v y = ell_m( f(1-t) P(t) ).
In particular F'_k kills E_l and E'_k kills F_l when k+l <= p-1.
*Proof.* Lemma 1 gives the spanning. For v = b w, y = w' eta (w a word in A and I-C), v y = ell_m(w^ w'^ 1), since a word in A and I-C is a combination of words in A, C of no larger length. The letters of w^ move to the left factor by
ell_m((1-t)^i (1-t) g) = ell_m((1-t)^{i+1} g) and ell_m((1-t)^i Jg) = ell_m((1-t)^{i+1} g)/(m+i+1) (integration by parts). These are the rules of the model of shift m in x = 1-t. QED

**Lemma 3 (first stage, prefixes).** In an opening z_1 != 0. For r <= n, the words of length <= r-1 restricted to stages 1..r span K^r. In type 1: d_1 = 0; y_1 = P(0) z_1 for (y,P) in S_k, so F_k vanishes at stage 1; and the words of lengths 1..r-1 restricted to stages 1..r span {y : y_1 = 0}.
*Proof.* (w z)_1 is a multiple of z_1. Restriction to 1..r commutes with A, D; the spans by length start with dimension 1 and grow strictly until they are constant. In type 1, row 1 of (mu+1)Az = Dz is d_1 z_1 = 0, so nonempty words vanish at stage 1 and have P(0) = 0. QED

**Lemma 4 (separation).** In a minimal realization of order p, both openings are separated through k if 2k <= p-1. An opening of type 1 is also separated through k if 2k = p. If 2k = p, in any type, {P : (0,P) in S_k} has dimension <= 1.
*Proof.* Left opening: if (0,P) is in S_k, (2) with the rows b(I-C)^a shows that P is orthogonal to P_{p-1-k} for (1-t)^m. If p-1-k >= k, (G) gives P = 0. If p = 2k, P in P_k is orthogonal to P_{k-1}, a space of dimension 1 by (G'); in type 1 moreover P(0) = 0 by Lemma 3, so P = 0 by (G').
Right opening: the same with the columns C^a eta; f(1-t) is orthogonal for (1-t)^m, and in type 1 it vanishes at t = 1. QED

**Lemma 5 (growth).** If an opening is separated through j >= 1, then F_j != F_{j+1}. So f_k >= k - eps if it is separated through k-1.
*Proof.* Let U = F_j = F_{j+1}. U is invariant under A and D and contains (mu+2)A y - D y, y = Dz, by (1). Let D^+ invert the nonzero entries of D and be 0 elsewhere; it is a polynomial in D, so D^+ U is in U, and D^+ D y = y. So y - (mu+2) D^+A y is in U. D^+A preserves U and is nilpotent, so y is in U.
Then (Dz,0) and (Dz,x) are in S_j, so (0,x) is in S_j: not separated. QED

*Rows on stages 2..r.* In type 1 the spaces F_k and the words of positive length vanish at stage 1. A row "on stages 2..r" is a row supported there; products with A, D are taken modulo entry 1. For such a row u put M_k(u) = u D^k z, k >= 1.

**Lemma 6 (prefix rows, type 1).** (a) A row u on stages 2..r that kills F_r is 0 (r >= 1). (b) The rows on stages 2..r that kill F_{r-1} (r >= 2) form a space of dimension <= 1, and a nonzero one has a nonzero entry at stage r.
(c) If u != 0 is on stages 2..r+1 and kills F_r (r >= 2), then uA and u(D - d_{r+1}) are on stages 2..r, kill F_{r-1}, and are not both 0.
*Proof.* (a) Induct on r; r = 1 is empty. uA and u(D - d_r) are on 2..r-1 and kill F_{r-1}, because A F_{r-1} + D F_{r-1} + F_{r-1} is in F_r. So they are 0. (*) Put d = d_r. u D^2 z = (mu+2) uADz = 0 by (1), and u D^2 z = d uDz. If d != 0 then uDz = 0; if d = 0 then uD = 0 and uDz = 0.
So M_k(u) = 0 for all k >= 1. A word w of length l, 1 <= l <= r, satisfies w z - const D^l z in F_l, so u w z = 0. By Lemma 3, u = 0.
(b) A row with entry 0 at stage r is on 2..r-1 and kills F_{r-1}; it is 0 by (a). (c) The first two assertions are as in (a). If both rows were 0, the argument from (*) on (with r+1 stages, d = d_{r+1}; u kills F_r, hence all words of lengths 1..r) would give u = 0. QED

**Lemma 7 (moment alternatives, type 1).** Let r >= 4 and let u != 0 be a row on stages 2..r+1 that kills F_r. M_k = M_k(u), 1 <= k <= r. Then one of the following holds:
 (i) M_3 = ... = M_r = 0;  (ii) M_2 = ... = M_{r-1} = 0;  (iii) c := d_{r+1} = d_r != 0, uD = cu, M_1 != 0, and M_{k+1} = c M_k for 1 <= k <= r-1.
If r >= 5, (iii) is impossible.
*Proof.* Suppose (i) and (ii) fail. Let u' = uA (on 2..r) and u'' = u'A (on 2..r-1). u' kills F_{r-1}, u'' kills F_{r-2}. By (1)
 M_k(u') = M_{k+1}/(mu+k+1) (1 <= k <= r-1),  M_k(u'') = M_{k+2}/((mu+k+1)(mu+k+2)) (1 <= k <= r-2).
Since (i) fails, u'' != 0 and u' != 0. By Lemma 6(b), u(D - d_{r+1}) = th u' and u'(D - d_r) = ph u'' with th, ph in K, and u'_r != 0. Taking moments,
 (3) (mu+k+1-th) M_{k+1} = (mu+k+1) d_{r+1} M_k (1 <= k <= r-1),  (4) (mu+k-ph) M_{k+1} = (mu+k+1) d_r M_k (2 <= k <= r-1).
*d_r = d_{r+1}:* if M_k != 0 = M_{k+1} for some k in {2,...,r-1}, both are 0. Otherwise a nonzero M_k, k >= 2, makes all later moments nonzero; since (ii) fails, M_{r-1} and M_r are nonzero. Put X_k = (mu+k+1) M_k/M_{k+1} for k = r-2, r-1 (both >= 2, since r >= 4). Then d_{r+1} X_k = mu+k+1-th and
d_r X_k = mu+k-ph, so d_{r+1}(X_{r-1} - X_{r-2}) = 1 = d_r (X_{r-1} - X_{r-2}).
*End:* entry r of u(D - d_{r+1}) = th u' is u_r (d_r - d_{r+1}) = th u'_r. So th = 0, uD = cu and (3) is M_{k+1} = c M_k. Since M_2,...,M_r are not all 0, c != 0 and M_1 != 0.
*r >= 5:* u' is a nonzero row on 2..r that kills F_{r-1}, r-1 >= 4, and its moments c^k M_1/(mu+k+1), 1 <= k <= r-1, are all nonzero. So (iii) holds for u', and c(mu+k+1)/(mu+k+2) has the same value for k = 1 and k = 2, which is false. QED

## 4. The theorem for even orders, in full

**Theorem.** Let q >= 4 and m >= 0. Every realization (A, C, eta, b) of order 2q and index m has at least 3q-1 stages. (A eta = C eta is not assumed.)

Take a minimal one, of size s, and suppose s <= 3q-2. Use both openings of Lemma 2, of types eps (left) and eps' (right). Word lengths in (2) may add up to 2q-1.

**Step 1 (count).** Both openings are separated through q-1 (Lemma 4), so f_q >= q - eps, f_{q-1} >= q-1-eps, f'_q >= q-eps', f'_{q-1} >= q-1-eps' (Lemma 5).
- *eps = eps' = 0.* dim E_q >= dim S_q - 1 = q + f_q >= 2q by Lemma 4. F'_{q-1} kills E_q and f'_{q-1} >= q-1. So s >= 3q-1.
- *eps = 1, eps' = 0.* The left opening is separated through q, so dim E_q = q+1+f_q >= 2q; again f'_{q-1} >= q-1 and s >= 3q-1.
- *eps = 0, eps' = 1.* The right opening is separated through q, so dim E'_q >= 2q; E'_q kills F_{q-1} and f_{q-1} >= q-1. So s >= 3q-1.
- So **eps = eps' = 1**, that is, A eta = C eta and (m+1)bA = b(I-C). Then dim E_q >= 2q and f'_{q-1} >= q-2, so **s = 3q-2**. By Lemma 3, c_1 = 0 and c_s = 1.

**Step 2 (cut).** dim E'_{q-1} = q + f'_{q-1} >= 2q-2 and dim E_{q-1} >= 2q-2. So there are (v,f) in S'_{q-1}, v != 0 and v = 0 on the last 2q-3 stages, hence on stages 1..q+1; and (y,g) in S_{q-1}, y != 0 and y = 0 on stages 1..2q-3, hence on the last q+1 stages.
Lemma 3 gives f(0) = 0 (v_s = 0) and g(0) = 0 (y_1 = 0): f = x kap(x), g = t lam(t), kap, lam in P_{q-2}; f = sum_{k=1}^{q-1} f_k x^k, g = sum_{k=1}^{q-1} g_k t^k.
*f != 0:* otherwise v is in F'_{q-1} and kills E_q, which is everything on stages 1..q+1 (Lemma 3), so v = 0. *g != 0:* otherwise y is in F_{q-1} and is killed by E'_q, which is everything on the last q+1 stages.
**Since q >= 4, 2q-3 >= q+1.** So v y = 0; and vA is on stages 1..q, so v A y = 0. Let
 M_k = v C^k eta = ell_m(f(1-t) t^k),  N_k = b (I-C)^k y = ell_m((1-t)^k g),  1 <= k <= q  (lengths (q-1)+q).
Expanding g (for M) or f (for N) in v y = 0 and v A y = 0 (lengths 2q-2 and 2q-1),
 (5) sum g_k M_k = 0, sum g_k M_{k+1}/(k+1) = 0;  (6) sum f_k N_k = 0, sum f_k N_{k+1}/(m+k+1) = 0.

**Step 3 (both sides have type (iii)).** M_2,...,M_q are not all 0: otherwise kap(1-t) in P_{q-2} is orthogonal to P_{q-2} for t^2(1-t)^{m+1}, so f = 0. Likewise N_2,...,N_q are not all 0 (weight t(1-t)^{m+2} for lam). So v restricted to stages 2..q+1 is not 0. It kills F_q, and Lemma 7 with r = q applies to it.
In the same way it applies to y in the right opening, whose stage i is stage s+1-i. Let Pi be the monic polynomial of degree q-1 orthogonal to P_{q-2} for t(1-t)^{m+1} (G').

| type | v: condition on kap(1-t), of degree <= q-2 in t | y: condition on lam(t) |
|---|---|---|
| (i) | orthogonal to P_{q-3} for t^3(1-t)^{m+1} | orthogonal to P_{q-3} for t(1-t)^{m+3} |
| (ii) | orthogonal to P_{q-3} for t^2(1-t)^{m+1} | orthogonal to P_{q-3} for t(1-t)^{m+2} |
| (iii) | (t-c) kap(1-t) is a multiple of Pi, c = c_{q+1} = c_q | (t-(1-d)) lam(t) is a multiple of Pi, 1-d = c_{2q-2} = c_{2q-1} |

By (G'), in every case kap and lam have degree q-2, kap(1-t) is not 0 at t = 1 and lam is not 0 at t = 0. So **f_1, f_{q-1}, g_1, g_{q-1} are not 0.** If v has type (i), the second equation of (5) is g_1 M_2/2 = 0, so M_2 = ... = M_q = 0; if it has type (ii), it is g_{q-1} M_q/q = 0, with the same
conclusion. Both are excluded. By (6) the same holds for y. So both have type (iii), and c, d != 0. **For q >= 5 this contradicts Lemma 7.**

**Step 4 (q = 4).** Now s = 10, c = c_4 = c_5, 1-d = c_6 = c_7, M_k = c^{k-1}M_1, N_k = d^{k-1}N_1, M_1 N_1 != 0. So (5) and (6) say
 g(c) = 0, int_0^c g dt = 0;  f(d) = 0, int_0^d x^m f dx = 0.
With g = const t(t-c)(t-e): int_0^c t(t-c)(t-e) dt = c^3(2e-c)/12, so e = c/2. With f = const x(x-d)(x-e'): int_0^d x^{m+1}(x-d)(x-e') dx = d^{m+3}/(m+3) * (e'/(m+2) - d/(m+4)), so e' = d(m+2)/(m+4). By the table,
 Pi = (t-c)(t-(1-d))(t-(1-e')) = (t-(1-d))(t-c)(t-c/2).
Hence 1-e' = c/2, and the roots of Pi, with multiplicity, are c, c/2, 1-d. Here
 Pi = t^3 - 12/(m+8) t^2 + 36/((m+7)(m+8)) t - 24/((m+6)(m+7)(m+8))
(insert int t^a(1-t)^{m+1} dt = a!(m+1)!/(m+a+2)! in the three orthogonality conditions). The relation 1-e' = c/2 and the sum of the roots are linear in c, d:
 c/2 + d(m+2)/(m+4) = 1,  3c/2 + 1 - d = 12/(m+8).
Their determinant is not 0, and the solution is c = 2(7m+20)/D, 1-d = 3m/D, D = (m+8)(2m+5). The second symmetric function c^2/2 + (3c/2)(1-d) = 36/((m+7)(m+8)) becomes
 (7m+20)(23m+40)(m+7) = 36(m+8)(2m+5)^2,  that is  **17m^3 - 5m^2 - 680m - 1600 = 0.**
Modulo 17 the left side is -5m^2 - 2, which is 0 only if m^2 = 3 mod 17, and 3 is not a square modulo 17. This contradiction proves the Theorem. QED

*For m = 0* the two linear equations give c = 1, 1-d = 0, so Pi(1) = 0, against (G'); the cubic is not needed. This ending is about as short as the one in Section 1 of PROOF.md and needs no case distinction on the roots.

**Corollary.** A realization of order p >= 8 and index 0 has at least p+3 stages.
*Proof.* Let (A, C, eta, b) have order p and index m. bA vanishes at the last stage, and bA w eta = ell_m(J w^ 1) = ell_{m+1}(w^ 1) for |w| <= p-2. Because A is lower triangular, the first s-1 entries of w eta depend only on the first s-1 stages. So bA on the first s-1 stages gives a realization of order p-1, index m+1 and size s-1.
After p-8 steps the order is 8, the index p-8 and the size s-(p-8) >= 11. QED

## 5. Attempts to break it

**10-stage data in characteristic P** (`extremal.py`, `verify_datum.py`) [F]. For q = 4 all denominators and all Gram determinants used above are products of primes <= m+8. So for P > m+8 the proof, with the resultant of PROOF.md at the end, is valid over F_P unless P divides the cubic, and only then can a 10-stage realization exist.
(The hand version of the last step also divides by 2m+5.)
The values are -1600 = -2^6 5^2 (m = 0), -2268 = -2^2 3^4 7 (m = 1), -2844 = -2^2 3^2 79 (m = 2), -3226 = -2 * 1613 (m = 3), -3312 = -2^4 3^2 23 (m = 4).
I used the structure forced by the proof (nodes 0, c_2, c_3, c, c, c', c', c_8, c_9, 1, four-stage blocks at both ends, then linear systems for the stage values and for A). **Realizations exist for (m,P) = (2,79), (3,1613), (4,23)**; all have eta_i != 0, so after rescaling they are tableaux with c = A1. `verify_datum.py` checks all
255 words with integer arithmetic and no shared code. On each of them, for columns and rows: first relations, f = 0,1,2,3, dim E = 1,2,4,6,8, supports 1..5 and 6..10, type (iii) on both sides, (2), (5), (6), the formulas for f and g, and the three roots of Pi.
Controls: for (2,83), (1,101), (3,79) and for (2,79) with random c, d the pairing system is inconsistent in every trial that was not discarded because random nodes coincided or were special. (For m = 0 the forced nodes coincide, c = 1 and c' = 0, so this construction does not apply.)
Consequences: in these three cases the cubic is the only obstruction; and the theorem for all m does not extend to "characteristic larger than m+8". By the same remark Theorem 1 (m = 0) holds in every characteristic P >= 11 [P, by inspecting the denominators].

**Openings** (`openings.c`) [F]. All openings of type 1 on q+1 stages with eta_i in {0,1}, c_2 = 1, F_k from its definition through all words, no pruning except irreducibility.

| q | field | mu | C | openings tested | with a row killing F_q | (o) | (i) only | (ii) only | (iii) | outside | violations of (4) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 4 | F_5 | 0 | diagonal | 12628630 | 652 | 6 | 48 | 54 | 544 | 0 | 0 |
| 4 | F_7 | 0 | diagonal | 285467448 | 2436 | 60 | 240 | 300 | 1836 | 0 | 0 |
| 4 | F_7 | 2 | diagonal | 285467448 | 2376 | 60 | 240 | 300 | 1776 | 0 | 0 |
| 5 | F_7 | 0 and 1 | diagonal | 81740724 each | 1680 | 120 | 720 | 840 | 0 | 0 | 0 |
| 4 | F_5 | 0 | control: entry (5,4) of C free | 63586672 | 2432 | 96 | 240 | 336 | 544 | **1216** | 0 |
| 3 | F_7 | 0 | control: q = 3 | 59750 | 738 | 20 | 60 | 80 | 90 | **488** | 0 |
| 4 | F_7 | 0 | control: irreducibility dropped | 322828856 | - | - | - | - | - | - | **102918312** |

For q = 5 every one of the 2436 five-stage openings with a row killing F_4 was extended by all sixth stages; by Lemma 6(c) nothing else can carry a row killing F_5. (A first run with q = 5, mu = 0 crashed because of an array bound in my program;
it was fixed and the q = 5 runs were repeated in full. The q = 3, 4 runs do not reach that bound.)

The rows that also occur in `order8/alternatives.log` (F_5 both, F_7 with mu = 0 and q = 4, F_7 with q = 5) agree with it exactly; mu = 2 over F_7 was not run there. At q = 3 the alternatives fail, so q >= 4 in Lemma 7 is necessary; with a nondiagonal entry of C they fail at q = 4; without irreducibility (4) fails.
A row counted under (o) has M_2 = ... = M_q = 0; it also satisfies (i) and (ii).

**Methods** (`methods.py`) [M]. Butcher (6,7), Cooper-Verner (8,11), Stepanov (10,15), their reflections, all their peelings down to order 4 (index up to 6), and padded versions with A eta != C eta and (m+1)bA != b(I-C): growth, F'_k E_{p-1-k} = 0, E'_k F_{p-1-k} = 0, (4), Lemma 7, (2) and (3). No violation.

## 6. Why (8,11), (6,7), (10,14) are not excluded: the author's explanation

- **(8,11): confirmed** [M]. f = 0,0,1,2,4 on both sides, dim T_3 = 6, the smallest support in T_3 is 1..6; the rows on 2..5 that kill F_3 have dimension 2; the moments of v are nonzero and not geometric; c_5 != c_6; <om g> = <t om g> = <om Jg> = 0.
- **(6,7): confirmed** [M], [F]. v on 1..4 and x on 4..7 overlap at stage 4; <om g> != 0, <om Jg> = 0. Lemma 7 is false for r = 3 (table above).
- **(10,14): confirmed by counting** [P]. Here s = 3q-1 with q = 5, v reaches stage q+2 = 7, and with dim F_4 = 3 the rows on 2..6 that kill F_4 have dimension 5 - 3 = 2. Nothing can be evaluated, since Cat(10,14) is empty.

## 7. Consistency of the three documents, and how to merge them

They are consistent: I found no statement in one that contradicts another. They do not use the same definitions.

| | order8 | order9 | order11 | proposal |
|---|---|---|---|---|
| object with output row | "datum", eta arbitrary; Section 2 drops A eta = C eta | "datum", requires eta_1 != 0 and A eta = C eta | "realization" | realization (Def. 1) |
| object without output row | not named | not named (SHARED: "datum") | "datum", spanning required, shift m | opening (Def. 2) |
| row spaces | T_k, F'_k, weights are polynomials in t containing (1-t)^m | T_k, V_j, weights in t, m = 0 | E'_k, F'_k, polynomials in x = 1-t without the factor | E'_k, F'_k, in x = 1-t |
| spanning | minimality | minimality among data, columns only; the reflection by Lemma 1 again | minimality, both sides | Lemma 1 |
| growth | from b C eta != 0 | quoted from the three-halves note | from separation | Lemma 5 (enough for all uses) |
| prefix rows | (4) | Lemma 2 | Lemma 2, both types | Lemma 6, plus the type 0 version of order11 |
| five-stage openings | Step 4 | Lemma 3 | Steps 1, 2 | Lemma 7 |

The letters p (order, and a row), r (index, and a row), h (defect row, and test polynomial), q, m, w (word, and a row in order9), u (row in order9, column in order11 Section 4) are each used twice.

How each proof uses the common statements:
- **order9.** V_j is contained in F'_{j+1}, so its count follows from Lemmas 4, 5 and e_s not in E_4 (order11, Section 4, with q = 4). Its Lemma 3 is Lemma 7 with r = 4 once (i), (ii) are excluded by part (a) of its proof; that part needs separation and dim F_3 = 2, dim F_4 = 3.
  Its Lemma 4 becomes a consequence of Lemma 7: a nonzero row on 2..6 that kills F_5 has type (i) or (ii); its image under A would be a multiple of u, whose moments are all nonzero, or 0; both are impossible by Lemma 6(c) and the moments. (The direct proof there is equally short.)
- **order11, Theorem 2, type 1.** Its Step 2 follows from its Step 1 and Lemma 7. To include type 0, state Lemmas 6 and 7 for an opening of type eps, without exceptional row if eps = 0, with rows on stages eps+1..r+1 and moments k = eps..r, r >= 3+eps:
  (i) M_k = 0 for k >= eps+2; (ii) M_k = 0 for eps+1 <= k <= r-1; (iii) as before. The proof is the same, with Lemma 2 of order11 in place of Lemma 6(a).
- **order8.** In a merged paper the case q >= 5 is not needed: equality s = 3q-2 forces f_5 = 4 in type 1, while Theorem 2 of order11 gives f_5 >= 5. Only q = 4 remains. Moreover f_j = j-1 (j <= 4) holds there on both sides, so part (a) of order9, Lemma 3, could replace the exclusion of (i), (ii) by (5), (6).
  The exclusion by (5), (6) is shorter and needs no dimension of F_3, F_4.
- **Weights.** For s >= p+3 at all p >= 8 only (8,10) with m = 0 is needed: orders 9 and 10 have the counts 12 and 14 (order11, Section 5), and p >= 11 is Theorem 1 of order11. General m is needed only to replace the statement of Butcher that `writeup/proof/proof.tex` quotes (Sp_n(8,10) empty for all n).

Suggested order for one paper: (G), (G'); Definitions 1, 2; Lemmas 1-7 (both types); counts for p = 2q and p = 2q+1; order 8; order 9; surplus theorem; p >= 11; order 10.

## 8. Corrections, with replacement text

1. **Section 2, "(i), (ii) are impossible".** "As in Step 5, deg kap = q-2 and kap(1) != 0" refers, in type (iii), to Q(1) != 0, which Step 5 reads off the explicit cubic. Insert before that sentence:
   "*Gram fact, second form:* the polynomials of degree <= k orthogonal to P_{k-1} for t^i(1-t)^j form a line, and a nonzero one has degree k and no zero at 0 or 1. (Otherwise divide by t or 1-t, or use that the degree is < k, and apply the Gram fact.) Apply it with k = q-2 in (i), (ii) and with k = q-1 to (t-c) kap in (iii)."
2. **Section 2, case (c).** Replace by: "(c) h' = 0 != h: stage s of h' = 0 gives c_s = 1, so every (v,om) in S'_k with om = (1-t)^m f/m! has v_s = f(1) b_s. If (0,om) is in S'_q, then f = (1-t) f_1 with f_1 in P_{q-1}, and (2) with C^a eta, a <= q-1, gives f_1 = 0. So dim T_q = q+1 + dim F'_q >= 2q.
   T_q kills F_{q-1}, and dim F_{q-1} >= q-1: s >= 3q-1."
3. **Section 2, "Moments".** After "(mu = 0 for the columns, mu = m for the reflected datum)" add: "For the reflected datum, A, C, eta, b, c_i stand for A^T, I-C, b^T, eta^T, 1-c_{s+1-i}, and M_k for <(1-t)^{m+k} g>/m!; so c = c_{q+1} = c_q there means 1-c_{2q-2} = 1-c_{2q-1}. In type (iii), (t-c_{2q-2}) lam is orthogonal to P_{q-2} for the same
   weight t(1-t)^{m+1}."
4. **Section 5, second item.** The parenthesis "(If this fails, then vA = 0, or for q = 5 vAA = 0, and (o) or (i) holds trivially.)" does not cover q = 5, r = 3 (there only vAAA = 0). Replace by: "(No case is lost: if u != 0 is on stages 2..r+1 and kills F_r, then uA and u(C-c_{r+1}) are not both 0, by the argument for (4), so stages 2..r carry a nonzero row that
   kills F_{r-1}.)" My enumeration without this restriction gives the same counts for q = 4 over F_5 and F_7.
5. **Attribution.** Add to Section 6: "(4) and the moment alternatives for mu = 0, including the impossibility of (iii) for q >= 5, are in `writeup/proof/proof.tex` (Lemma 'weights above the stage count', Propositions 'cut relation', 'moment supports' and the one before it) and, for five stages, in Lemma 'Prefix weights' of the three-halves note. New here are the shift mu and
   the version for data." Section 6 now credits only `order9/SHARED.md`.
6. **Section 1, Data.** The parenthesis on b_1 is needed only if Cat(8,s) is defined by the words of positive length (as in `proof.tex`); PLAN.md includes the empty word. Replace by: "(If Cat(8,s) is defined by the nonempty words only, first change b_1 so that b eta = 1; nonempty words vanish at stage 1.)"
7. **Section 2, q = 4.** Optional: replace the resultant by the hand computation in Step 4 above; then delete the label [X] there.
8. **Names.** `alternatives.c` and `test_methods.py` refer to "Lemma 1, 2, 3"; PROOF.md has no lemmas with numbers (they are the growth statement, (4) and Step 4). "NOTES" in Section 3 means `cat10_theory/NOTES.md`; "Leads 1-3" in Section 6 refers to the supervisor's message and means nothing to a reader; delete or state them.
9. **Status line.** "not yet checked by anyone else" can be updated. I found no leftover placeholders and no wrong formula.

## 9. Where a reader would stumble

- "Datum" changes meaning between Sections 1 and 2, and "order" and "index" appear only in Section 2.
- Step 1: why F_j = F_{j+1} gives an invariant subspace (A F_j + C F_j is in F_{j+1}) is not said.
- Step 1: "dim E_k = k+1 + dim F_k" uses that the second components of S_k fill P_k (the powers of C).
- Step 3: "we ignore their first entry" is used for uA, whose entry at stage 1 is in general not 0. It is harmless because F_k and the words of positive length vanish at stage 1.
- Step 4: r is a row, after being an index in Step 3; p is a row, and the order in Section 2; h is a row in Step 1 and a polynomial in the Gram fact.
- Step 4: (iii) is derived also when c = 0; that c != 0 comes only in Step 5.
- Step 5: that (3) holds for the reflected pair (om and g exchanged) deserves a sentence in Section 1; it is given only in Section 2.
- Section 2: the reader has to rebuild Step 1 with b of weight (1-t)^m/m!; the constants m+1, m+2 in h' and zY - (m+2)zA come from int_t^1 (1-u)^j du = (1-t)^{j+1}/(j+1).

## 10. Scripts

Run from this directory. Logs are in `logs/`.

| Script | Command | Content |
|---|---|---|
| `poly.py` | `python3 poly.py` | constants of Step 5; Q_m for symbolic m; own resultant; the hand version of the last step |
| `openings.c` | `cc -O3 -o openings openings.c; ./openings P mu q mode [stride]` | exhaustive tests of (4) and Lemma 7, with controls |
| `own.py`, `methods.py` | `python3 -B methods.py` | lemmas on existing methods, reflections, peelings, padded data (coefficients from `../lib.py`) |
| `extremal.py` | `python3 -B extremal.py` | 10-stage realizations over F_79, F_1613, F_23 and all statements of the proof on them |
| `verify_datum.py` | `python3 verify_datum.py` | stand-alone check of `datum_m*_F*.txt` |
| `relaxed.py` | `python3 -B relaxed.py` | point counts for the relaxed Step 4 |
