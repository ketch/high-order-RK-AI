# Check of `moderate/cert15/NOTES.md`: an explicit method of order 15 with 30 stages

Date: 2026-12-08. Independent check by an AI agent; not a review by a human specialist, not formalized.
Version checked: the file dated 2026-12-08 05:02 (SHA-1 begins with 0c401a68bc7e).
Labels: [P] proved by hand (rederived here); [X] exact computation; [I] ball arithmetic (own code); [N] numerical; [Q] quoted.
Notation as in the notes. BUILD = `nonlinear/build/NOTES.md`, LOWER = `quadratic/lower/NOTES.md`, EXPLICIT2 = `moderate/explicit2/NOTES.md`.

## Verdict

**Correct: there is an explicit Runge-Kutta method with 30 stages, real algebraic coefficients and classical order 15 (exactly 15) [P]+[I].**
Theorem F, its corollary, the two constructions and the certificate are correct. I found no gap in the proof of Theorem 1.
There is one wrong remark, which Theorem 1 does not use: "m = 0 is Theorem E" (error 1 below). Some sentences should be more precise (2 to 5).

"Own code" means: written from the text; no file of `cert15/` is imported. Taken from there as data: 12 digits of eight unknowns (start of Newton's method), the rational free parameters, the decimal tableau, and the two solutions modulo 131.
I read `equations.py` after writing my equations, and `build.py`, `certify.py` after my construction had reproduced the tableau. Both codes follow the same text, so their steps are similar.

## 1. Theorem F [P]: correct

| Step | Verdict | What was checked |
|---|---|---|
| Relations (1), (2), (3) | correct | With R f(t) = f(1-t), RJR is the integral from t to 1, the adjoint of J. So b2 u(A2,X2) r = nu(u~(J,1-s)1) = <u(J,t)a> if nu(f) = <a(1-s) f(s)>; u~ is u read backwards. rho(1-Ct)^i has the functional psi((1-s)^i .), so a = pi t^i. y(a) is allowed for a of any degree. |
| Corrected Y | correct | l_i has degree g-1 <= n; U_1 - Y(0) = 0, so Y(0) = y0 stays. [h^j]Y has degree <= min(j,n): for j <= n it is that of y, for j > n by b_i in P_n. |
| Explicitness, count | correct | eta_i (i <= m) uses U, k of tau_1..tau_i, the marks, Y. A stage s > m uses these and G_1..G_(s-1). New stages: g' + n2 - m. |
| (H4) | correct | It is used twice: eps^i is the unit vector on the first m reversed stages, so eta = sum eta_i eps^i also holds there and (4) is one equation for all stages; and the order p-1-v in step (v). |
| (i) | correct | F = O(h^(n+1)), so F_pi = O(h^(n+1)). G_s = z_s(F-F_pi)(X2_s) + O(h w_s), so G, eta, w are O(h^v) by induction. Only v <= n+1 is needed. |
| (ii) | correct | Neglected: h Z^2 = O(h^(2n+3)) and h w_s^2 = O(h^(2v+1)). The second one needs 2v >= p. z_s != 0 follows from (H3). |
| (iii) | correct | deg Q_j <= j-1-g = I-1+a. If rho_s = 0, the node is a mark and (F-F_pi)(X2_s) = 0. |
| (iv) | correct | i <= I-1+a <= I+e; the word X2^(i-I) has length <= e. |
| (v), y(JF) and xi | correct | abs(u) = k-1+sum l <= sum i - 1 <= p-j-1. j >= n+1 gives <= e. For xi: <= e-a; i <= I-1 uses (H2) with length e+1-a; i >= I uses (H1) with (e-a)+1+(a-1) = e. The matrix factors have the same order on both sides. |
| (v), eta | correct | eps^i is a column of numbers and eta_i a vector-valued series that starts at h^v. So the scalar factor is b2 u eps^i with abs(u) <= p-1-v, which is 0 by (3). No property of eta_i other than its valuation is used. In particular eta_i need not have polynomial form. |
| Corollary | correct | p_i(X_I) = 0 for i < I and p_I = 1, so a_I = r(w). With s = 1-t the condition is F(0) = sum a_i psi(p_i F) on P_(e+1). |

No hypothesis is missing. Theorem E (its definition of "admissible at e" is written out in Theorem F; dense order is defined with degree <= n, as `checks/nonlinear/CHECK.md`, remark 1, asks), Lemma A and Lemma B are quoted correctly.
Lemma 1 of LOWER is stated there for a node x different from all nodes. The notes use it when x differs from the nodes in the support of m'. The proof is the same (LOWER says so after its proof), and these differences are certified.

**Tests [X modulo 2^61-1]**, `theoremF.py`, all rooted trees, random data:
- 13 choices of (n, e, v, m, I), p = 7 to 9, m = 0 to 3, v = n and v = n-1, and one case of Theorem E (m = 0, n = e = 4, p = 10), with new marks: order exactly p, 28 methods. Four more with tau at a mark and rho = 0 there: order p.
- Null rows of order p-2-v only: order p-1 in all five cases. 2v < p: order 2v in all four cases. So both hypotheses are needed.

## 2. Construction (Sections 3 and 4 of the notes) [P]: correct

*Seed.* Cooper and Verner's coefficients were typed independently and tested exactly over Q(sqrt 21) (`cv15.py`) [X]: all 200 conditions through order 8 hold, 282 of 286 fail at order 9; weights 0 at the stages 2 to 7; valuations of the stage errors infinity, 2, 3, 3, 4, 4, 4, 5, 5, 5, 5.
b C^i is good of order j for i+j <= 7: (R2) concerns trees with l+i+k+1 <= 8 vertices; (R3): 2*5 >= 8.

*First part.* I rederived each row of the table.
- The polynomial q vanishes at 0 and 1 and is orthogonal to 1, t, t^2 [X]. Kernels: <q> on P_5; <Jq, (t-s1)q> on P_6 for E_0, E_1, mu, mu t, nu; <Jq> after T; 0 after H.
- T vanishes on J of the kernel because J((t-s1)q) = J(tq) - s1 Jq; tJq = J(tq) + JJq.
- Stage 16 (E_W, order 7) needs all functionals on P_6. m' = 0, so the error is O(h^8). Stages 17 and 18 (order 8) need I_X1, I_X2 on P_7 as k-rows of order 7. H, T have order 7 and stage 16 is good of order 7. So the errors are O(h^9), as Theorem F needs for marks with n = 8.
- All supports lie in stages with errors O(h^5) or better, and 10 >= j+1 for j <= 8. Lemma A needs no condition on the stages used only in g.

*Second part.* (A) gives T; H(JJq) = 0 follows from sJJq = JJ(sq) + 2JJJq. X_1 drops out of (B), (C), since psi p_0 = psi p_1 (s - X_1). Chain stages have order 6 = e+1, H has order 5 = e. This gives (H1) for i <= 5 and (H2) for i <= 4. Null row of order 6 = p-1-v, v = 8, 2v = 16 >= 15.
Count: 18 + 13 - 1 = 30; p = 8+5+2 = 15.

## 3. Certificate [I]: correct

- `zero15.py`: the 20 equations, written from (A) to (D). With T(x) = x - Y F(x) on a box of radius 2^-700: abs(Y F(x0)) <= 9.6e-345, norm of 1 - Y F' <= 5.1e-196. So there is exactly one zero, F' is nonsingular, and the coordinates are algebraic. The zero is also unique in a box of radius 2^-60. It agrees with the center in `param.json` to 3.3e-286 (there r is written in powers of 1-t).
  F' is badly conditioned (smallest singular value about 2e-15 [N]), which does no harm at 1200 bits.
- `construct15.py`, `run15.py`: the whole construction with balls. Every inequality used in the proof is recorded: pivots, node differences on supports, z, rho_s, pi(1-ct_s), differences of the marks, the last entry of the null row, and T((t-s1)q), H(Jq), E_W(JJq). **All are proved nonzero: 341 numbers in my list too; the smallest is H(Jq) = 3.4e-9 in the second part.** Orders and valuations are asserted with integers.
- The coefficients that I obtain have radius at most 1.3e-319 and differ from `erk15_30_cert.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) by at most 5.0e-101. So "within 1e-99" is correct. max abs(a) = 1688.007 (entry 20,17), max abs(b) = 0.817.
- *Controls* (`controls15.py`, `zero15.log`): the contraction test fails after a change of X2 by 1e-30, after a change of the right side of (D) by 1e-60, and with the 12-digit start values. The construction stops if any one of d, w, m1, m2, m3, X2, X3, X4 or sqrt 21 is changed by 1e-30, and if s1 is a node in use.

## 4. Do these parts give all 141,083 conditions exactly?

Yes [P]. Krawczyk's test gives an exact zero, so (A) to (D) hold exactly. The kernels then show that each overdetermined linear system is consistent, and the certified pivots show that its solution is the one computed from the square part. So all hypotheses of Theorem F hold exactly. Its conclusion holds for every f, and the elementary differentials are independent. No enclosure that contains 0 is used as an equality.

Consistency tests:
- [N] `treetest.py` on the decimal tableau, 400 bits: 141,083 trees through order 15, largest defect abs(gamma b.Phi - 1) = 5.0e-94. At order 16 all 235,381 defects are >= 3.8e-8. Control: one entry changed by 1e-30 gives defects from order 3 on.
- [I] Order 16 fails for the exact method: 16 b c^15 - 1 = -8.5e-8, proved nonzero. So the order is exactly 15. (That *every* condition of order 16 fails I tested only numerically.)
- [X] `prime15.py`: the two solutions modulo 131 satisfy my 20 equations, and my construction with random free parameters gives 30 stages with **0 of 141,083 conditions failing modulo 131**, for both.
- [X] With a null row of order 5 instead of 6, modulo 131: all conditions through order 14 hold, 30,130 of 87,811 fail at order 15. This is the number in the notes.

## 5. Errors and statements to change

1. **Wrong (not used for Theorem 1): "m = 0 is Theorem E of BUILD".** Theorem F requires an integer v <= n with 2v >= p, so e <= n-2. Theorem E allows e <= n. Repair: allow v <= n+1. The proof does not change ((i) needs only v <= n+1; in (ii) replace 2n+1 by 2n+3). For v = n+1 the conditions are e <= n and null rows of order e, and m = 0 is then Theorem E. Four tests with v = n+1, m = 1, 2 gave order p [X modulo 2^61-1].
2. *Too short:* Result 2 of Section 1 says that a null row of order e+1 is enough. Also needed: e <= n-2, the node of tau equal to that of the last stage of the linear system, and a nonzero last entry of the null row.
3. *Too strong as a general statement:* "Sharpness: with a null row of order e only, the order is p-1". Proved is "at least p-1" (the same proof modulo h^p). "Exactly" is an observation in examples.
4. State in Section 4 that Lemma 1 of LOWER is used with nodes that differ only on the support of m'. The seed has two stages with node d.
5. State the field in Theorem F (characteristic 0; for the tests modulo a prime, a characteristic larger than p).

The statements on minimality, rational coefficients and the degree of the field are stated as open, which is right. The number 31 of D. K. Zhang is quoted; I did not check it.
Not checked: `scan.py`, the statement that all six zeros give methods, the enumeration over other primes, Section 8 of the notes except the next section.

## 6. Other points

- *Exchange of w and 1-X_4* [I]: the exchanged point also satisfies the equations, and the construction passes for all six roles of the marks (12 choices tried, max abs(a) between 1.9e5 and 2.4e9). The marks, w and 1-X_4 in `explicit2/methods/erk15_30_b.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) are those of the exchanged point [N, double precision]. **So exact methods of order 15 exist for the exchanged point too** (with my free parameters; those of that file were not certified).
- *Order 20, 49 stages (EXPLICIT2)*: **Theorem F has the right form for it, but existence is not proved.** n = 10, e = 8, v = 10, m = 1, g = 5, I = 6: 2v = 20 = p, null row of order 9, 26 + 24 - 1 = 49 stages. There is no margin in 2v >= p.
  - [N] From the tableau (`other15.py`): stages 16, 24, 25, 26 have errors O(h^11) and nodes equal to interior 11-point Lobatto nodes; stage 23 (w = 0.711433580217) has an error O(h^10), not better; all functionals on P_9 belong to rows of order 9 of the first 26 stages (inconsistency 4e-72), so the dense order is 10.
  - [P] (H4): t times the derivative of P(t) represents f(1) on P_9, where P is the Legendre polynomial of degree 10 on [0,1]: integrate by parts. Its zeros are 0 and the nine interior Lobatto nodes. So the corollary applies if w is none of the other five nodes, which is true.
  - (H1), (H2), (H3) are known only from the numerical tests in EXPLICIT2, which I did not repeat. An existence proof needs a certified zero of its equations. EXPLICIT2 reports a singular Jacobian matrix if w is prescribed; so w has to be an unknown.

## 7. Files and commands (this directory; Python with mpmath; one core, under 20 s and 0.8 GB each)

    python3 -B numbers15.py ; python3 -B cv15.py ; python3 -B zero15.py ; python3 -B run15.py
    python3 -B theoremF.py ; python3 -B prime15.py ; python3 -B controls15.py ; python3 -B other15.py
    python3 -B treetest.py ../../moderate/cert15/erk15_30_cert.txt (removed 2026-12-12; see realization/cleanup/METHODS.md) 15        (trees15.log; 16: trees16.log)
    python3 -B treetest.py ../../moderate/cert15/erk15_30_cert.txt (removed 2026-12-12; see realization/cleanup/METHODS.md) 9 25 9 1e-30      (trees_control.log)

mpmath is used only for approximations (Newton's method, the matrix Y) and for printing. The bounds use Python integers only.
