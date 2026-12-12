# After a step of growth two, the next step has growth at least four, from degree 13 on

Date: 2026-12-08. One AI agent. Not peer reviewed, not formalized.

**Current status (2026-12-12):** the bounds 141 at order 50 and 340 at order 100 were raised to 143 and 351 (FINDINGS 173, `../growth13/`; FINDINGS 205, `../h1_lemmaIprime/`). The open question (b), d_10 >= 17, is proved in `../growth12/NOTES.md`, Theorem 1 (FINDINGS 163).

**Checked twice, separately:** `../checks/growth11a/CHECK.md` (line by line) and `../checks/growth11b/CHECK.md` (from the statements, with own proofs of Lemmas 1 to 3 and searches for counterexamples). The theorem and the bounds are correct. Both checkers found that 5.3 (D = k-2, N = 8) uses (5.2) outside the range for which it is stated; both closed this in the same way, and the first one also by a shorter proof of 5.1 and 5.3 (its Section 3: the functionals that kill the plane are the iterated integrals up to X, so xi = X and be = -2). Smaller omissions are closed there too. The places are marked **[corrected]** below. Section 8 was not checked.

**Status.** d_k = dim F_k.
- **Theorem 1 [P]:** *let k >= 13 and 2(k+1) <= p. If d_(k+1) = d_k+2, then d_(k+2) >= d_(k+1)+4*, at every end, over every field of characteristic 0, for tableaux with the fewest stages for their order. The new part is that growth 2, 3 is impossible; growth 2, 2 is excluded in `../growth10/`. The proof is by hand.
- **Lower bounds that follow [X]** (Section 7): nothing new up to order 31; **78, 82, 85, 89, 92, 96, 99, 103, 106 at orders 32 to 40** (with growth10 alone 77, 80, 83, 87, 89, 92, 95, 99, 101); 141 at order 50, 340 at order 100.
- **The bound m1 = 7 suggested in growth10, Section 9, is false for functionals [X]:** eight rows with two alpha exist for every k >= 8 (Section 6). So the conditional statement there (growth >= 3 from k = 12 on) has no basis in this form.
- **Open:** candidate (c), growth >= 3 in every single step; (b), d_10 >= 17; (d) was not treated. Section 8.

Labels: [P] proved by hand here; [X] exact over Q or integers; [M] modulo a prime; [Q] quoted.
[S2] = `../superlinear/step_two/NOTES.md`; [G9] = `../growth9/NOTES.md`; [G10] = `../growth10/NOTES.md`; [CK] = `../checks/growth10/CHECK.md`.
**Used from [G10]:** Lemma 4 (ii) (x <= 4) only in the repaired form ([CK], 2.1), Lemma 5, Lemma 6 with (4.3), (Q1), (Q2), (Q4), (Q6). Section 6 there ("deg U <= 8" has a gap) is not used, and [CK], 2.2 is not needed in the proof of the new part. The count uses the exclusion of growth 2, 2 for k >= 9.

## 1. Notation

As in [G10], Section 1: R_k(s), V_k, X(s), s_X, U_k(s), x, b, J, t, Q_1, alpha (order exactly k), beta (order exactly k+1), rho (order >= k+2), new, old, down. "Minimal" = fewest stages for the order.
For a state s with X(s) = 0: **Z = R_k(s), W = R_(k+1)(s)**, m = dim Z. Rows of Z are identified with their functionals on V_k, so x = k-m. A: W -> Z is injective and strictly lowers the last stage.
la(r): last stage of the row r. "r < r'" means la(r) < la(r'). Z_i: the rows of Z that end at or before i.
A functional f is written as a sequence f(t^n/n!), n = 1, ..., k, and **s^l** is the functional with value 1 at t^l/l! and 0 at the others. Then (fA)_n = f_(n+1) and (fC)_n = (n+1)f_(n+1), where f_(k+1) is the value of the row at t^(k+1)/(k+1)!.
**(N)** *If rC = cr+r', r' < r, then c is the node at la(r), and r' is 0 at all stages with node c.* This is the only way in which "C is diagonal" is used.
**(Run)** *Let g_0, g_1, g_2 in W, g_3 in Z, g_iA = g_(i+1), g_iC = xi g_i+(be-i)g_(i+1), i = 0, 1, 2. Contradiction.* (The nodes at la(g_1), la(g_2) are xi, so be = 0 and be-1 = 0 by (N).) The same with be-i replaced by be-i-i0.

## 2. One alpha: at most three rows, for any number of beta

**Lemma 1 [P].** *k >= 6, X(s) = 0, exactly one alpha <= s. Then dim R_k(s) <= 3.*

*Proof.* Take the state with m = 4. A: W -> Z is injective and strictly lowering with codimension 1, so Z = <t_0,...,t_3>, t_i = t_0A^i, W = <t_0,t_1,t_2>. W restricted to V_k is the annihilator of U_(k+1) cap V_k, which has dimension x+1, x = k-4 >= 2.
*(i) s^k is in Z.* Then U = U_k(s) has degree < k, dim Q_1(U) <= x+1, U = t^dP_(x-1) by (Q4), Z = <s^l: l < d or l > D>, W = <s^l: l < d or l > D+1>, D = d+x-1 < k. Let ep be the row that acts as s^k.
 **(T1)** *k-D <= 2.* Otherwise s^k, s^(k-1) are in W. Let mu be the value of ep at k+1. Then epC = mu ep+k ep A, so eta = epA is 0 at mu-nodes. eta acts as s^(k-1)+mu s^k; with value mu2 at k+1, etaC = mu eta+(k-1)etaA+(2mu2-mu^2)ep. Since eta < ep, the last term is 0, and eta has the node mu at its last stage. Contradiction.
 **(T2)** *d <= 2.* Otherwise there are u_1, u_2 in W that act as s^1, s^2. u_1A = mu1 ep, u_1C = (k+1)mu1 ep, mu1 != 0 (A is injective). So ep < u_1 and u_1 has the node 0. u_2A = u_1+mu2 ep, u_2C = 2u_1+(k+1)mu2 ep, so u_1 < u_2, u_2 has the node 0, and 2u_1+(k+1)mu2 ep is 0 at la(u_1). Contradiction.
 So m <= 1+2.
*(ii) s^k is not in Z.* Then Z is independent on V_(k-1), and for w, wA in W: (wC)J = wAC+wA^2 on V_(k-1), so (wC)J is in Z there.
 If t_3J is not in Z on V_(k-1): t_0C = g_0t_0+...+g_3t_3, g_3 = 0, then (from t_1) g_2 = 0, and (Run) applies.
 If t_3J is in Z: J(U cap V_(k-1)) is in U, so U = <p,Jp,...,J^(x-1)p>. Replace t^j/j! by z^j; then J is multiplication by z, t is z(d/dz)z, and U = hK[z]_(<x), deg h = 5. dim Q_1(U) <= x+2 and x >= 2 imply that h has at most one root other than 0, h = z^d(z-mu)^N, d+N = 5.
 If N >= 2, "value at z = mu" is in W and is an eigenvector of A; if N = 1, then d = 4, and s^1 is in W with s^1A = 0. Contradictions. If N = 0: Z = <s^1,...,s^4>, t_0 = s^4+..., t_0C = 4t_1+(lower), t_1C = 3t_2+(lower), so t_1 has the node 0 and (N) for t_0 is violated. QED

## 3. Two alpha and three beta: at most eleven rows

**Lemma 2 [P].** *Two alpha, two beta <= s, X(s) = 0. If one rho comes before the last of these four stages (e0 = 1 in [G10], Lemma 6), then dim R_k(s) <= 6.* So seven rows always have the form (4.3).

*Proof.* M' the last of the four, a beta; G' = R_(k+1)(M') = <g,rho,h'>, h' ends at M', rho A = g, rho C = xi rho, gC = xi g-gA, xi != 0; no f in R_(k+2)(s) has fA = rho [G10]. Suppose that there are two more rows f1, f2. f1C = xf1+s1, s1 = s11 g+s12 rho+s13 h'.
*gA, h'A, g, rho, h' independent.* After changing h' and f1: f1A = h'. After changing f2: f2A = f1+b rho, f2C = xf2+s2. (Q6) for f2: s1+h'+b(xi-x)rho+bg = s2A, which is in <gA,g,h'A>. So s13 = -1. (Q6) for f1: h'C = xh'+(s1-h')A, so M' has the node x. But s1 = f1(C-x) is not 0 at M'. Contradiction.
*Dependent.* Then some z in G', ending at M', has zA = rho, and f1A = z+ka rho after scaling. (Q6) for f1 gives zC = xz+[(x-xi)ka-1+s13]rho+(s12-ka)g+s11 gA. z acts as y'(xi)+m0 y'(0), zC as y(xi)+xi y'(xi). Comparing (independent functionals for k >= 5): x = xi, m0 = 0, zC = xi z+rho, against (N) at la(rho). (This is the argument of [CK], 2.2.) QED

**Lemma 3 [P].** *k >= 6, X(s) = 0, both alpha and all three beta <= s. Then dim R_k(s) <= 11.*

*Proof.* Let M be the last of the five special stages. If M were an alpha, there would be one alpha and three beta before it, against Lemma 1. So M is the third beta, and dim R_k(M-1) <= 7 by Lemma 6 of [G10]. (Its use of (Q3) is covered by Lemma 1.)
G = R_(k+1)(M), Y = R_(k+2)(M), e0 = dim Y, dim G = 3+e0, dim R_k(M) = 5+e0. After M there are q stages rho. On Q = R_(k+1)(s)/G = R_(k+2)(s)/Y: C is diagonalizable, A^2 = 0, AC = CA. Let K1 = {f in R_(k+2)(s): fA in G}; the kernel of A on Q is K1/Y.
G1 = {g in G: gA in G} has dimension >= 2(3+e0)-(5+e0) = 1+e0. K1A cap G1A = YA, since A is injective and K1 cap G = Y. So dim K1 <= (3+e0)+e0-(1+e0) = 2+e0. So **dim ker A <= 2 on Q and q <= 4**.
Twelve rows would mean seven rows before M, e0 = 3, q = 4. Then ker A = im A has dimension 2 and dim K1 = 5.
*K1A is in R_(k+1)(M-1).* Otherwise there is ps in K1, an eigenvector of C on Q, psC = y ps+s0, s0 in G, with (psA) not 0 at M. (Q6) for ps at the stage M: c_M = y. Take f with fA = ps+g, fC = yf+s', g, s' in G. (Q6): s0+psA+g(C-y)+gA-s'A = 0. At M: s0 = -psA != 0. But s0 = ps(C-y) is 0 at M. Contradiction.
By dimension K1A = R_(k+1)(M-1) = <l,l',f1,f2,f3> in the notation of (4.3) (Lemma 2). So there is ph in K1 with phA = f2. (Q6): phCA = f2C+f2A = x'f2+vl+l' = (x'ph+vf1+f2)A, so phC = x'ph+vf1+f2. So vf1+f2 is 0 at all x'-nodes. The last stage e2 of f2 is after M' and has the node x' (f2C = x'f2+vl). f1(C-x) = -l-b(x'-x)l' is 0 there and x != x', so f1 is 0 at e2. Contradiction. QED

## 4. The list of cases

Let k >= 13, two alpha, three beta. x goes from k to 0.

| before s_X | rows | s_X and later | k at most |
|---|---|---|---|
| both alpha, three beta | 11 (Lemma 3) | down, b = 2, F_(k+2) exhausted: 2 (Lemma 5 of [G10]) | 13 |
| both alpha, at most two beta | 7 ([G10], Lemma 6, (Q2)) | down, b = 2: 4 (Lemma 4) | 11 |
| one alpha | 3 (Lemma 1) | old alpha, b = 2: 4 | 7 |
| one alpha | 3 | down, b = 1: 1 (Q4); alpha new: 1; b = 2: 4 (or alpha old: 1) | 9 |
| no alpha | 0 | old alpha, b = 1: 1; alpha: 1; 4 | 6 |
| X = 0 always | 11 | | 11 |

Lemmas 4 and 5 of [G10] do not use the number of beta. So **k = 13, eleven rows before s_X, and U = U_13(s_X-1) = U_13(s_X) is a plane.** Section 5 excludes this.

## 5. Eleven rows and a plane [P]

k = 13, m = 11, state s_X-1. By Lemma 3 (a) of [G9] (F_(k+2) is exhausted at s_X, dim Q_1(U) <= 4): JU = <z1,z2>, tz1' = az1-g z2, (t-X)z2' = -g'z1, X != 0, 2 <= a < n, gg' = n(n-a), and U contains no monomial. So dim Q_1(U) = 4.
By Lemma 1 at most 4 rows end at or before the second alpha. **So at least the last seven stages of Z are not alpha.** This is the contradiction we aim at.

**5.1 Functionals that kill U.** d, D: lowest order and largest degree in U. *U is not of the form <p,Jp>:* otherwise some element of JU is in U; comparing orders at 0 and values at X one gets tz1 = -g(t-X)z2, and differentiation gives a+1 = gg' = n(n-a), so n = a+1 and U is spanned by monomials.
So, with t^j/j! -> z^j, dim(U+zU) = 4 = dim Q_1(U). If h is the greatest common divisor of U, z^2h'y/h is a polynomial for all y in U/h, so h = z^d. So no "value at z = mu" kills U+zU with respect to the degrees d..D+1, and the functionals on <t^d,...,t^D> that kill U form one chain under A: **G_0, ..., G_(N-1), (G_i)_n = G_(n+i), N = D-d-1.**
For N >= 3: G_iC = xi G_i+(be-i)G_(i+1), i <= N-2. (The coefficient of G_(N-1) in G_iC is 0 for i <= N-3, since JG_(N-1) is not in the span on degrees < D: this would mean U = <p,Jp>. Then shift.) Equivalently (n-be)G_n = xi G_(n-1). xi != 0, since otherwise U would be spanned by monomials. The sequence is continued to n < d with this recurrence.
m = (d-1)+(k-D)+N.

**5.2 D = k.** r = d-1, r+N = 11. Z = <G_0,...,G_(N-1),s^1,...,s^r>; W has codimension 1 in W+ = <G_0,...,G_(N-2),s^1,...,s^r>, W = ker l. On W+: G_iA = G_(i+1), s^lA = s^(l-1), s^1A = 0, s^lC = l s^(l-1), and the formula for G_iC (no s^(k+1) occurs, because s^k is not in Z). l(s^1) != 0 if r >= 1.
Let e^1, e^2, ... be the entries at the last stages of Z, from the last one down. As functionals on Z, on W+:

    e^(j+1)(wA) = sum over v <= j of rho_v e^v(w) + rho l(w),     e(wC) = c e(w)+si l(w)   (c the node).              (5.1)

*r >= 2.* As long as e(s^1) = 0: si = 0. If c = xi, e is in <G_0*,G_(be+1)*>; if c != xi and e(G_(N-1)) = 0, then c = 0 and e = s^r* up to a factor. The first e with c != xi and e(G_(N-1)) != 0 has as support on the G_i a final segment that starts at 0 or be+1, and by (5.1) it lies in {0,1,be+2}; so N <= 3. So at most 3 entries (4 if N <= 3) come before the first e with e(s^1) != 0.
 For that e: rho = 0 and e(s^1) = sum rho_v e^v(s^2), which is 0 if r >= 3. Contradiction. If r = 2: c = 0 gives si = 0 and 2e(s^1) = 0, a contradiction; so si != 0, and l is 0 on G_3,...,G_7 by (5.1) (**[corrected]**: this needs that an entry with G_(be+1)* forces be = 0; checks, 2.4 and Section 3). These are in W, against (Run).
*r = 1.* In the same way one of the first three entries has e(s^1) != 0, rho = 0, and either l is 0 on G_3,...,G_8, against (Run), or c = 0 and e = s^1*. Take only the rows with entry 0 at this stage: <G_0,...,G_9>, and at least six of the last stages are not alpha. This is the next case.
*r = 0, or the rest of r = 1.* Z = <G_0,...,G_M>, M = 10 or 9, W = ker l in <G_0,...,G_(M-1)>.
 **Lemma 4.** *At most four of the last stages are independent on W before the first alpha (from the end).* The span of the entries is, step by step, <G_0*,...,G_(g-1)*>+<E^1,...,E^u>, E^v_(i+1) = E^(v-1)_i, E^0 = l (for i >= g at the time when E^v is added).
 - *A new G_g* has the node xi; G_g*C = xi G_g*+(be-g+1)G_(g-1)*. C is diagonalizable on the span of the entries. So g <= 2 (be = 0 and be = 1 otherwise).
 - *E^1, node xi+ka:* (ta-i)l_i = ka l_(i-1) for g < i <= M-1, ta a constant. If ka = 0, l has at most one nonzero entry in [g+1,M-1] (**[corrected]**; l_g can be nonzero too), three consecutive zeros remain, and (Run) gives a contradiction. So ka != 0, the support of l there is [i0,M-1], and i0 <= g+2 by (Run).
 - *E^2, node xi+ka':* dividing by l_i, a polynomial of degree 2 in i with coefficient 1/ka-ka'/ka^2 of i^2 has at least 3 zeros. So ka' = ka, and E^2C = (xi+ka)E^2+(be-ta-1)E^1 modulo the G*. So ta = be-1.
 - *E^3:* in the same way (degree 3, at least 4 zeros) the node is xi+ka and the coefficient of E^2 is be-ta-2 = -1. Contradiction. So u <= 2. QED

 Seven or six are needed. Contradiction.

**5.3 D < k.** s^k is in Z (row ep; T = la(ep)). W is the annihilator of Q_1(U), so (T1), (T2) hold: D is k-1 or k-2, d <= 2, N >= 8. If d = 2, u_1 acts as s^1; ep < u_1, node 0. There are g_i in W, i <= N-2, with (g_i)_n = G_(n+i), and for small i (i <= N-3 if D = k-1, i <= N-4 if D = k-2; **[corrected]**: for D = k-2, N = 8 the proof below also needs i = 5 = N-3. This is allowed, because be = 2 or 3 there and the value of g_(N-2) at t^k/k! can be chosen by the recurrence; first check, 2.1)

    g_iA = g_(i+1)+nu_i ep,   g_iC = xi g_i+(be-i)g_(i+1)+(k+1)nu_i ep.                                              (5.2)

*Above T* there are at most g_0, g_1 and u_1: the nodes of the g_i are xi there, and be = i if g_i and g_(i+1) are both above. So la(g_i) <= T for i >= 2. Write g_i = gh_i-ka_i ep, gh_i < ep. (5.2) gives nu_i = ka_(i+1) and, with c the node at T,

    (k+1-be+i)ka_(i+1) = (xi-c)ka_i.                                                                              (5.3)

**D = k-1 (N >= 9).** If all ka_i = 0 (i = 2..7), (Run). So some ka_i != 0, and T is the last stage of a row of W.
 *c = xi:* ka_i != 0 for at most one i > 2, and then be = k+1+i-1 is large. Among g_3, ..., g_6 there are two consecutive ones with ka = 0, and be would be their index; without such an i, (Run) for g_3, g_4, g_5. Contradiction.
 *c != xi:* ka_i != 0 for all i from some i0 <= 4 on. Z_(T-1) has at least 7 rows, so its last three stages are not alpha. It is <gh_j,...,gh_(N-1)>, j <= 2, with gh_iA = gh_(i+1), gh_iC = xi gh_i+(be-i)gh_(i+1) on the kernel of ka, as in Lemma 4 with l = ka. An entry of the type E^1 satisfies (th-i)ka_i = om ka_(i-1) with constants th, om; by (5.3) its node is c.
 But y_i = g_i(C-c) = (xi-c)gh_i+(be-i)gh_(i+1) is 0 at c-nodes, and E^1(y_i) = (xi-c)ka_(i-1)+(be-i)ka_i = k ka_i != 0. Contradiction. So the three entries are gh_j*, gh_(j+1)*, gh_(j+2)*, against g <= 2 in Lemma 4.
**D = k-2 (N >= 8).** ep is in W, ze = epA is not, epC = c ep+k ze, so ze is 0 at c-nodes. gh_i is in W, gh_iA = gh_(i+1)+ka_i ze, gh_iC = xi gh_i+(be-i)gh_(i+1)+k ka_i ze, with (5.3). Let c' be the node at la(ze); c' != c. At most gh_2, gh_3 are above la(ze) among i >= 2. For gh_i <= ze write gh_i = gg_i-ka'_i ze, gg_i < ze. As before ka_i = ka'_(i+1) and (k-be+i)ka'_(i+1) = (xi-c')ka'_i.
 Comparing with (5.3): **if gh_i, gh_(i+1) <= ze, then (c-c')ka'_(i+1) = 0, so ka'_(i+1) = 0 and ka_i = 0.**
 *gh_3 <= ze:* ka'_4 = ka_3 = 0, (k+4-be)ka_4 = 0; gh_3, gh_4 have the node xi, so be = 3; then ka_4 = ka'_5 = 0, and gh_4(C-xi) = -gh_5 although gh_5 has the node xi. Contradiction.
 *gh_2, gh_3 above ze:* be = 2. i = 4: ka'_5 = ka_4 = 0, then ka_5 = 0. gh_4(C-xi) = (be-4)gh_5, and gh_5 has the node xi. Contradiction.

This proves Theorem 1. QED

Range: U_(k+1)(n) = 0 needs 2(k+1) <= p.

## 6. Eight rows are possible for functionals [X]

`example8.py`: Z = <x1,I_0,...,I_6>, x1(f) = f'(0), I_i(f) the i-fold integral of f from 0 to 1. W: combinations a x1+sum p_iI_i with p_6 = 0 and a+sum (-ka)^i p_i/(i+1)! = 0. This is be = 0, ta = -1 in Lemma 4, with r = 1. Two alpha; nodes from the last stage down 0, 1, 1+ka, 1, 1+ka, and three arbitrary ones. Checked over Q for k = 8, 9, 13, 20.
It is a system of functionals at a single degree k, not an opening of a method. By Lemma 6 of [G10] it needs at least three beta. So for single steps m1 >= 8, and "at most 4 are left" gives at best k <= 12.

## 7. Lower bounds [X]

`count11.py 13`, with the two minimizations of `../growth10/count10.py`. All orders 18 to 100: `logs/count11.log`.

| p | 18-31 | 32 | 33 | 34 | 35 | 36 | 37 | 38 | 39 | 40 | 50 | 60 | 80 | 100 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| growth10 | | 77 | 80 | 83 | 87 | 89 | 92 | 95 | 99 | 101 | 135 | 172 | 246 | 334 |
| **with Theorem 1** | same | **78** | **82** | **85** | **89** | **92** | **96** | **99** | **103** | **106** | **141** | **178** | **252** | **340** |

## 8. Open

- **(c) Growth >= 3 in every step.** Missing: a bound for the number of rows with two alpha and *any* number of beta. I have a partial analysis, not a proof: if (wC)J in Z forces wC in W, eight rows are impossible; the other cases lead to the spaces of 5.2, and to spaces of polynomials in s (functionals that are combinations of s^1, ..., s^R), which I could not bound. If nine rows are impossible, then k <= 12, and the bounds would be 66, 70, 73, 77, 80 at orders 28 to 32 (the same as for k0 = 12). Conditional.
- With growth >= 3 only for k >= 14 or 15 the bounds up to order 50 would be the same as those of Theorem 1.
- **(b) d_10 >= 17** is a single step at k = 9; eight functionals show that the count used here cannot reach it.
- Growth 3, 2 (three alpha) was not treated.

## 9. Tests

- `flags.py` [M]: the systems of 5.2 modulo 11, 13, 17: the family of Lemma 4, all l with at most two nonzero coordinates, and some random l (not exhaustive). All entries that (5.1) allows are added. *Control:* complete systems are found for 7 and 8 rows (r = 1); this is how the example of Section 6 was confirmed. For 11 rows the entries reach rank at most 4, 5, 5, 3 on W for r = 0, 1, 2, 3, and at most 3 for r = 5, 7, 8, 9; nine are needed for a complete system and seven for the contradiction.
- Lemmas 1 to 3 and 5.3 were **not** tested by a program. [CK], Section 6 reports that its samples with e0 = 1 never reach seven rows, in agreement with Lemma 2.
- Stored methods were not tested: Theorem 1 needs p >= 28.

## 10. For a checker

1. Lemma 3: dim K1 <= 2+e0, and the entry at M when q = 4.
2. 5.3, D = k-2: the index ranges of (5.2) for N = 8, and the comparison of the two recurrences.
3. 5.1: that the functionals form one chain; W as the annihilator of U_(k+1) cap V_k (no degree drop at the down stage is assumed: D = k is the case without it).
4. Lemma 1 (ii), and Lemma 4: the number of indices i where l_i != 0.

## 11. Programs (laptop, one thread, each under 1 minute)

    python3 count11.py 13 write            (also writes lower_bounds_161.txt)
    python3 example8.py;  python3 count11.py 13                           logs/example8.log, logs/count11.log
    python3 flags.py P M r NR                                             logs/flags.log (parameters in each line)
