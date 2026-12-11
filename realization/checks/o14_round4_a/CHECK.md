# Check A of ChatGPT's round four on order 14 with 24 stages (A2 exclusions)

Date: 2026-12-11. One independent checker (AI agent, "checker A"); not peer reviewed, not formalized.
Scope: the certificate chain and its logic for the three A2 assignments: `cgpt/order14-24/round4.md`
(Sections "A characteristic-zero representation", "The local contributions at zero", "Separated fibres, the
modular upper bound and the exclusion"), `quartic-certificate.md`, `round4.log`, `interior/round4/`.
B–B parts of round4.md were rerun (they are in the same runner) but not checked.
Version checked: copy in `src/` taken 2026-12-11 21:24 (+03); SHA-256 of every file in `src_manifest.sha256`
(round4.md `b19f2b6c...`, quartic-certificate.md `c00808f5...`, round4.log `edd9cdf2...`). Nothing in `cgpt/` was edited;
every ChatGPT program was run from the copy.

Labels: [P] re-derived by hand; [X] own exact computation; [R] ChatGPT's program rerun on the copy, output
compared; [M] modulo a prime; [Q] quoted, not checked here (location given).

## 1. Verdict

| Claim (round4.md / quartic-certificate.md) | Verdict |
|---|---|
| (1) Common quartic / common quartic excluded over every field of characteristic 0 ("eleven-generator unit-ideal certificate") | **Correct as an argument, given the quoted inputs; but it is not a cofactor certificate.** See 2.1. The eleven polynomials are exactly the claimed necessary conditions [X]. An explicit identity sum c_i g_i = 1 over Q was not obtained (Singular over Q did not finish in about 1.5 h; 2.6). |
| (2) Common quartic / regular excluded: mixed same-point norms have rational gcd w^240 | **Correct, given the quoted inputs** [P, X, R, M]. Endpoint lower bound 240 reproduced by my own independent program [X]. |
| (3) Regular / regular excluded: gcd w^833 (w-1)^833 | **Correct, given the quoted inputs** [P, X, R, M]. Lower bound 833 reproduced independently [X]; reflection identity verified [P, X]. |
| Representation of the moving shapes (CRT over 45 primes, exact identities, "no height assumption") | **Correct** [X, P]: my own exact check of all identities, with the eight central forms regenerated from their definition. |
| Newton polygons / 19-row table | **Correct** [X]: my own Newton–Puiseux tree gives the same 19 terminal factors (e, d, edges, multiplicities); my own series and determinant program gives the same orders and exactness flags in all 19 rows, totals 240 and 833. |
| Pivot argument for orders at finite precision | **Correct** [P]. |
| Reflection identity Psi^reg_z(1-w) = z^40 Psi^reg_{1/z}(w) | **Correct** [P, X]. |
| "B–B (7 pairs) remains open" | Agreed. |

No error affecting a conclusion was found. Corrections and remarks (none changes a conclusion):

1. **Wording of claim (1).** quartic-certificate.md calls itself an "eleven-generator unit certificate" and says it
   "proves emptiness over the algebraic closure and applies the weak Nullstellensatz". It contains no cofactors.
   It is a proof of emptiness of the variety over Q-bar (norm divisor of degree 910 + its reflection, boundary
   charges, endpoint determinants), from which 1 ∈ I follows by the Nullstellensatz. The request to "expand
   sum c_i g_i = 1" therefore cannot be applied to ChatGPT's document; see 2.1 for what I did instead.
2. **Labels in `last_pair/a2_global_norm.py`.** Its output lines "[X] degree-910 rational divisor norm modulo 65537",
   "[X] reflected gcd degree 18 ...", "[X] exact boundary lower bounds exhaust the gcd ...", "[X] ... all 666 slots
   ... accounted for" are modular facts or are printed unconditionally (the boundary lower bounds are computed in
   other scripts, not in this one). They should be [M] (degree, gcd, unit quotient at 65,537) and [Q, round 3] (boundary
   charges). They are used correctly, as upper bounds.
3. **H_f, H_g are norms: a cleaner justification.** round4.md uses that H_g (and H_f) is exactly the norm of h(g)
   (h(f)) over the moving fibre ("Chow-form normalization", quoted from round three). This is needed for "a physical
   zero is a root of Psi". It can be checked directly on the exact cover (2.3, C2): the reconstructed P = 2 H_f m is
   primitive over Q[w] (content 2), so its leading coefficient 2 H_f has, at every finite w_1, order equal to the sum
   of the pole orders of Y = y(f)/h(f), which is at most the order of the norm of h(f); since deg H_f = 125 = d_f
   [Q: d_f <= 125, last_pair/README.md "The two hyperplane degrees"], equality holds at every w_1. H_g follows by the
   reflection symmetry (2.3).
4. The "case resources" lines and the rerun times differ (the workstation is slower); everything else in the log is identical.

## 2. Details

### 2.1 Claim (1): common quartic / common quartic

**The eleven generators [X].** `code/regen_eleven.py` builds them from the definitions (f = (t-G)q, q = t+q2 t^2+q3 t^3+q4 t^4;
g = (t'-H)r, r = t'+r2 t'^2+...; B(a,b) = ∫ a(t) b(1-t) dt; the eight central forms B(op f, g), op ∈ {L, Lx, LJ, Lx^2,
LxJ, J^2, xJ^2, J^3}, L = x-w (interior/README.md, Branch 3); left tail B(J^2 q,(t'-(1-w))g); right tail
B((t-w)f, J^2 r) (last_pair/README.md); u q4 r4 - 1) with sympy integration, and compares them with the output of the
copy of `a2_solver_input.py both 0 outer`: **each of the eleven is a nonzero rational multiple of mine**
(`logs/regen_eleven.log`). The normalizations q1 = r1 = 1 and q4 r4 != 0 follow from G H f_1 g_1 f_5 g_5 != 0 [Q, last_pair
README "Two common-quartic ends"]; with them f and g are nonmonomial even when G = 0 or H = 0 [P].

**The argument of quartic-certificate.md [P, given the quoted parts].** I read it line by line.
- A common zero with w != 0,1 lies on the residual curve (nonmonomial shapes; finite fibres [Q]) and has
  Q_L = Q_R = 0 (round three's identity Res_{4,3}(F,L) = a_4^5 det M with F(G) = 0 and L(G) = S(J^2 q) = 0, a_4 = q4 != 0) [P].
- So w is a root of gcd(N(w), N(1-w)), N = H_f^2 H_g^4 Norm(Q_L~) of degree 910. Modulo 65,537 both have full degree and
  the gcd is A^10 B^2 (A = 2w-1, B = 66w^4-...) [M, R]; hence the rational gcd has degree <= 18 and divides A^10 B^2 up to
  units at p. The characteristic-0 charges (2 per node of B, 2 + 8 at w = 1/2) [R, rerun in 2.6] attain
  the modular multiplicities, which are upper bounds for the characteristic-0 ones; so every left zero over A B = 0 is one
  of the recorded boundary points, which violate f_5 != 0 or the normalization [P].
- w = 0, 1: the two 70-square determinants in G and the row-span certificates at G = 0, 1 and at the roots of P_2..P_5
  [R, `a2_quartic_endpoints.py`, 2.6] exclude both endpoints; the deductions from the row spans are correct [P].
- Hence the variety over Q-bar is empty and 1 ∈ I over Q (weak Nullstellensatz + descent: a linear system over Q
  solvable over Q-bar is solvable over Q) [P].

**Reruns [R].** The rerun of `round4/checks.sh` includes `a2_global_norm.py` (65,537; with the new separation check):
identical output. The round-three pieces used above (`a2_quartic_boundary.py`, `a2_constant_contact.py 2..5`,
`a2_quartic_endpoints.py`, and the msolve unit basis at 65,537): rerun, all agree with the document (2.6).

**Explicit certificate.** Not obtained (2.6).

### 2.2 Rerun of the round-four verifiers [R]

`ws/run_round4_keep.sh` = top-level `run_all.sh round4` + `interior/round4/checks.sh`, on the copy, on the workstation
(FLINT 3.6.0, python-flint 0.9, sympy 1.14), keeping the work directory. All 75 cases passed. After removing the
"case resources" lines, `logs/rerun_round4_ws.log` is **identical** to `round4.log` (`diff` empty), including the
SHA-256 `dbfa020b...` of the reconstructed integer cover, all 8+1 `verify_cover` identities, all 19 Newton paths, all 19
order rows, totals 240/833, the modular gcds at 1,000,003 over 20,043 nodes (no collision, no rejected node), the
positive control (gcd = N_Q of degree 910) and the deletion control (degree 11,385, order 1,756 at 0).

### 2.3 Own exact checks of the cover [X] (`code/own_cover_checks.py`, `logs/own_cover_checks_C1_C4.log`)

Input: ChatGPT's reconstructed file `integer-system` (P, U_1..5, V_1..5, H). Own code, python-flint `fmpz_mpoly`:
- C1: the leading Y-row of P is 2 H(1-w); deg H = 125; H(0) H(1) != 0.
- C2: content of P in Z[w] is 2 (degree 0): P is primitive over Q[w] (used in remark 3).
- C3: h(U) = P_Y and h(V) = H P_Y exactly; y(U) = Y P_Y - 40 P exactly (i.e. y(U) ≡ Y P_Y mod P).
- C4: for each of the eight central forms, **regenerated from B(op f, g)** (not read from ChatGPT's file),
  B_k(w; U, V) is divisible by P in Z[Y, w]. (I also checked separately that ChatGPT's `central_matrix.global_forms`
  are proportional to my forms: `logs/forms_check.log`.)

Logic of "no height assumption" [P]: whatever integers the CRT produced, C1–C4 are exact identities. P (degree 40 in Y,
squarefree and avoiding the ten constant values at (p, w) = (1000003, 2), hence generically over Q) has 40 distinct roots
over Q(w)-bar; at each, U/P_Y and V/(H P_Y) are normalized shapes satisfying the eight central equations, not on a
constant section, with y/h = the root. So they are 40 distinct moving points; since the moving fibre has degree 40
[Q, last_pair README], they are all of it. Correct; the only quoted input is the fibre degree 40.

### 2.4 The local contributions at w = 0 [X, P]

- **Newton–Puiseux tree** (`own_cover_checks.py` C5, C6; `logs/own_newton_tree.log`): P(0, Y) = content × (268Y+145)
  (333Y+137)(1154Y-655)(1427Y+768)^2 (Y-5)^3 (3Y+2)^5 (7Y-4)^8 (4Y+9)^8 (13Y+7)^11; the roots of multiplicity 3, 5, 8, 8, 11
  are the values y_i/h_i of the monomials t^1, t^2, t^4, t^3, t^5. My own tree has 19 terminal factors and 40 sheets and
  is **identical** to ChatGPT's (same slopes, edge factors, multiplicities). (A first version of my code dropped the rows
  above the edge before the translation and gave a different, wrong tree; after the fix it agrees. Recorded because it
  shows that the comparison is sensitive.)
- **Orders** (`code/own_orders.py`, `logs/own_orders_N1.log`): own implementation from the definitions: Puiseux series
  by Newton iteration over K = Q[a]/(L) (K-series stored as d power series in t), f = U(Y)/P_Y(Y),
  g = V(Y)/(H_g P_Y(Y)); moments; the 4×4 quartic Gram matrix of round3.md; the prefix pieces D, E, U, V, F, B built
  **symbolically as polynomials in G** (ChatGPT evaluates at 13 values of G and interpolates); Sylvester matrices at
  degrees (7,12) and (3,3); J_4; determinant orders by the pivot argument at ChatGPT's precisions N. Result: **all 19
  rows agree with round4.log in every number** (Q, the three intermediate orders for I_L and I_R and their exactness
  flags), and the totals are mixed 240, regular 833. The normalizing factor H_g is a unit at every sheet, and every
  shape series is integral (asserted).
- **Weights** [P]: d = degree of the terminal factor = number of geometric sheets of the row (the e root-of-unity
  twists of a ramified row are among the d conjugates, since the edge polynomial has degree k - j = number of roots);
  each sheet contributes ord_t / e in w-units; so a row contributes (d/e)·min(q, r) to the mixed norm. Sums checked.
- **Pivot argument** [P]: if v is the least valuation (< N) in the matrix, every entry of the pivot row is divisible by
  t^v, the multipliers a_ij/a_jj are known modulo t^(N-v), hence the Schur complement is known modulo t^N; det = pivot ×
  det(Schur); an all-zero r×r remainder has valuation >= rN. ChatGPT's `orderdet` implements exactly this (its quotient
  is wrong beyond t^(N-v) but is multiplied by entries divisible by t^v, and the product is truncated at t^N). The lower
  bound for I (subtract 3 ord Res(D,E) + 15 ord J_4 only when both are exact, otherwise use 0 from polynomiality) is
  valid, given the identity I Res(D,E)^3 J_4^15 = Res(F,B) [Q, end_checks/README.md "Removing the rank-three Hankel factor"].
- **Divisibility in Q[w, z]** [P]: each coefficient in z of Q~ + z I~_R on a sheet is divisible by t^min(q,r); the norm is
  the product over the 40 sheets; ord_0 H_f = ord_0 H_g = 0 (C1). So w^240 | Psi^mix and w^833 | Psi^reg coefficientwise in z.

### 2.5 The exclusion logic and the reflection [P]

- **A physical zero is a common root of Psi_1, Psi_2 away from 0, 1.** A physical pair at node w_0 has w_0 ∉ {0,1}
  [Q, last_pair README A2: "The endpoints have already been excluded"], nonmonomial shapes, hence lies on the moving
  curve [Q: finite fibres for w != 0,1; no isolated components]; the two cuts vanish at the same point (Q = 0 at a
  common-quartic end [P, round3 identity], I = 0 at a regular end [Q, needs J_4 != 0, end_checks README]). The homogeneous
  section Q h(f)^67 + z I_R h(g)^4 (resp. I_L h(f)^69 + z I_R h(g)^69) vanishes there for all z. Because H_f, H_g are the
  norms of h(f), h(g) (remark 3), Psi_z equals the norm of that section up to a constant, so its order at w_0 is the sum of
  the local orders over the places above w_0, which is >= 1. So w_0 is a root of gcd(Psi_1, Psi_2) over Q.
- **Upper bound** [P, M]: the interpolants at 1,000,003 are reductions of the rational Psi_z (p-integral values at
  distinct nodes < p; degree bounds 11,885 and 20,010 from the bundle degrees [P, given (125,125,40) Q]; full degree
  attained, six extra nodes agree). Hence deg_Q gcd <= 240 (resp. 1,666). With the lower bounds of 2.4 the rational gcd is
  exactly w^240 (resp. w^833 (w-1)^833), so w_0 ∈ {0, 1}: contradiction. The argument is complete.
- **Reflection** [P, X]: `code/forms_check.py` shows exactly that the Q(w)-span of the eight central forms at (w; f, g)
  equals the span at (1-w; g, f) (rank 8 of the 16 forms, symbolically and at w = 7/19), and that the left tail maps to the
  right tail (`logs/forms_check.log`). So the moving curve is reflection invariant; by definition I_L(1-w; g, f) =
  I_R(w; f, g) (same polynomial I, same h on both sides) and H_f(1-w) H_g(1-w) = H_g(w) H_f(w). Exchanging the two
  summands in each of the 40 factors gives Psi^reg_z(1-w) = z^40 Psi^reg_{1/z}(w); Psi^reg has degree <= 40 in z; writing
  Psi^reg = sum_k c_k(w) z^k, c_k(w) = c_{40-k}(1-w), so w^833 | c_j for all j implies (w-1)^833 | c_j. Correct.

- **Doubled precision** (`logs/own_orders_N2.log`, N = 2N_ChatGPT + 4): every quartic order and every right-cut
  order is now exact, and in every row the minimum min(q, r) (resp. min(l, r)) is attained by an exact order equal to
  ChatGPT's lower bound. So the row contributions are the exact orders for generic z, and the totals 240 and 833 are
  exact; this matches the modular upper bounds (ord_0 = 240 and 833 at 1,000,003).

### 2.6 Round-three reruns and the explicit identity

**Round-three pieces of quartic-certificate.md, rerun on the copy** (`ws/run_quartic_round3.sh`,
`logs/rerun_quartic_round3.log`) [R, M]:
- msolve (current-source build, banner 0.11.0) on `a2_solver_input.py both 65537 outer`: `[1]` (unit basis modulo 65,537) [M].
- `a2_quartic_boundary.py`: boundary charges (1,3): 2 and 2 (orbits of degree 1 and 4), (2,4): 6, (3,5): 10, total 90
  distinct charges; identical to round3.log.
- `a2_constant_contact.py j`, j = 2..5: lower bounds 2, 4, 6, 8, charges 4, 4, 6, 8 (total 22), as in round3.md and
  quartic-certificate.md. **round3.log is stale here**: it shows 5 and 6 for j = 4, 5 (charges 5 and 6), from an
  earlier version of the program. Only the j = 5 value (8 at w = 1/2) is used in quartic-certificate.md; the current
  code gives it.
- `a2_quartic_endpoints.py`: the two w = 1 projections have degree 246, their gcd has degree 66 and divides
  G^20 (G-1)^18 P_2 P_3^2 P_4^2 P_5^2 (asserted: same degree, exact division); exact row-span certificates at G = 0, 1;
  at each quartic orbit a residue place gives rank >= 69 of 70 and the unique projective g has support {k-1, k}.
  **No log in ChatGPT's folder records this program's output**; my rerun agrees with every statement of
  quartic-certificate.md, "The endpoint fibres of the actual ideal". I read the program: the rank >= 69 modulo p is a
  valid lower bound for the rank over the number field, and the row-span test checks a pivot row equal to a multiple
  of the target unit vector.

**Explicit identity sum c_i g_i = 1 over Q.** quartic-certificate.md provides no cofactors. I tried to produce them
myself: Singular 4.4.1, `std` of the eleven generators over Q (degrevlex), then `lift` (scripts `code/eleven_*.sing`,
checker `code/check_cofactors.py`, which parses Singular's output itself and expands the sum with python-flint).
Result: **no identity obtained.** `std` over Q ran 1 h 35 min (1.2 GB resident) and `slimgb` over Q ran 1 h 9 min (3.6 GB) without finishing; I stopped both (workstation, one core each, 32 GB cap). `lift` was therefore not attempted and `check_cofactors.py` was only tested on its parser. For comparison, Singular's `std` modulo 32,003 had not finished after about 7 minutes (stopped),
while msolve's F4 modulo 65,537 needs about 2 minutes. So the unit-ideal claim rests on the proof of
quartic-certificate.md (checked above), not on an explicit identity.

## 3. What the exclusion rests on

Quoted, not checked by me (README Sections 6–10 and the A2 notes; partly checked elsewhere in the project, see
`realization/checks/order14_24_a/CHECK.md`, which covers Sections 1–5 only):
1. The A2 setup: the eight central equations are necessary; ends are on the regular or common-quartic component of
   ordinary II-beta F2; physical guards w(1-w) != 0, f_1 f_5 g_1 g_5 != 0, G H != 0 (README Secs. 6–10, interior/README.md).
2. Necessity of the cuts: I(S) = 0 at a regular end (J_4 != 0, the divisibility I Res(D,E)^3 J_4^15 = Res(F,B) and the
   degree 69, end_checks/README.md); Q = 0 at a common-quartic end (round3.md; the identity was not re-derived here).
3. The central curve: finite fibres over w != 0,1; ten constant sections with multiplicities 1,1,2,2,...,5,5; moving
   fibre of degree 40; hyperplane degree d_f = d_g <= 125 (last_pair/README.md "A2").
4. Modular data: the gcds at 1,000,003 (rerun [R]; also [Q] at 1,000,003 and 998,244,353 by our finish agent, with its own
   cut circuit). Only the full degrees and the gcd degrees are used, as upper bounds.

Checked here: the eleven generators; the exact cover identities; primitivity of P and the norm property of H_f, H_g;
the Newton tree; all 19 order rows; the weights and totals; the pivot argument; the reflection identity; the
exclusion logic.

**What remains open for order 14 with 24 stages (linear problems):** the seven B–B pairs (finite, not excluded, on
either side); and the quoted inputs above (README Secs. 6–10 have not had an independent check). Branch 1 is [X] per
FINDINGS 208 (rests on README Secs. 6–10 and Singular's Gröbner basis over Q).

## 4. Files

- `src/` unmodified copy of `cgpt/order14-24/` (do not commit); `src_manifest.sha256`.
- `ws/run_round4_keep.sh`, `ws/run_quartic_round3.sh`: workstation runners for the copies.
- `code/regen_eleven.py`, `code/forms_check.py`, `code/own_cover_checks.py`, `code/own_orders.py`,
  `code/check_cofactors.py`, `code/eleven_*.sing`.
- `logs/`: `rerun_round4_ws.log` (+ filtered diff inputs), `regen_eleven.log`, `forms_check.log`,
  `own_cover_checks_C1_C4.log`, `own_newton_tree.log`, `own_orders_N1.log`, and the Singular / round-three logs.
