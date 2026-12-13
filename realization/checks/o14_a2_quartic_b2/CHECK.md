# Second independent check: A2, common quartic / common quartic (FINDINGS 215 (c))

Date: 2026-12-13. Checker: an agent working for the realization supervisor. Second check of claim (c) of FINDINGS 215;
the first check is `realization/checks/o14_round4_a/` (read only after the work below was done, see Section 8).

**Claim checked.** The eleven polynomials of the double-common-quartic outer chart (ten bilinear forms and
u q4 r4 - 1, in q2, q3, q4, r2, r3, r4, w, G, H, u, with q1 = r1 = 1) have no common zero over the algebraic closure
of Q; hence they generate the unit ideal of Q[q2, ..., u] (weak Nullstellensatz). Sources:
`cgpt/order14-24/quartic-certificate.md`, `round4.md`, `round3.md`, `interior/last_pair/README.md`,
`interior/last_pair/quartic-tensors.json` (data only).

Labels: [P] proved by hand, [X] exact computation over Q or a number field, [M] modulo a prime, [Q] quoted,
[H] heuristic. No cgpt code was run or imported; the JSON tensor file was only compared with my own forms.

## Verdict

**The claim holds** [P, X, M], given the quoted A2 setup (Section 7). Every decisive quantity was recomputed with my
own code and a different method where possible; all agree with ChatGPT's numbers. The proof is an emptiness argument,
not a cofactor identity: I also could not produce an explicit certificate (Section 6). One point of ChatGPT's
argument that was only quoted before (finiteness of the central fibres for w != 0, 1, used to put every common zero
on the residual curve) is now checked exactly [X] (Section 3.2); the generic multiplicities of the constant sections
and the moving degree 40 are also checked [X] (Section 3.3).

| Step | Verdict |
|---|---|
| 1. The eleven generators from the definitions | Correct [X]: my forms are constant multiples of the ten forms in `quartic-tensors.json`. |
| 2. Q_L = Q_R = 0 at every common zero | Correct [P, X]: det M lies in the ideal (S(J^2 f), S(J^2 q)) by Cramer's rule; S(J^2 f) = -(form 7 - w form 6). |
| 3. A zero with w != 0, 1 lies on the residual curve C | Correct [P, X]: nonmonomial shapes [P]; fibres finite for all w != 0, 1 [X, new]. |
| 4. Norm N_L of degree 910, reflection N_R(w) = c N_L(1-w) | Correct [P, M]: own fibre-algebra computation at two new primes, two chart choices; reflection [P] and [M]. |
| 5. gcd(N_L, N_R) = A^10 B^2 over Q, A = 2w-1, B = 66w^4-132w^3+84w^2-18w+1 | Correct [M + X]: upper bound modulo two primes (full degree 910); lower bound from exact local orders. |
| 6. Charges: 2 at each root of B, 2 + 8 at w = 1/2 | Correct [X], and exact (orders equal to 2, 2, 8, not only lower bounds), own local computations. |
| 7. All zeros over A B = 0 are the deg-3 shape or the monomial t^5, both outside the chart | Correct [P]. |
| 8. Endpoint fibres w = 0, 1 | Correct [X]: own determinants give exactly ChatGPT's gcd G^20 (G-1)^18 P2 P3^2 P4^2 P5^2; exact row-space tests exclude every root, cross-checked by standard bases over the number fields. |
| Explicit cofactor certificate | Not obtained (Section 6). |

## 1. The generators [X]

`forms.py` builds, from the definitions only (B(t^i, s^j) = i! j!/(i+j+1)!, J = integration from 0, f = (t-G) q,
g = (s-H) r, q = q1 t + ... + q4 t^4, r likewise): the eight central forms B(h, g) with
h in {(t-w)f, (t-w)tf, (t-w)Jf, (t-w)t^2 f, (t-w)tJf, J^2 f, tJ^2 f, J^3 f} (README Section 6), the left tail
B(J^2 q, (s-(1-w)) g) and the right tail B((t-w) f, J^2 r) (last_pair README). `compare_json.py`: each of the ten is a
nonzero constant multiple of the corresponding form of `quartic-tensors.json` (`two_quartics`) [X].
`write_inputs.py` writes the eleven primitive integer generators (`gens11.txt`).

Reflection [X]: under (q, r, w, G, H) -> (r, q, 1-w, H, G) the two tails are exchanged (same Q-span), and the Q(w)-span
of the eight central forms, as bilinear forms in the coefficients of f and g, is invariant (`compare_json.py`,
`reflect_central.py`). So sigma: (f, g, w) -> (g, f, 1-w) maps the central variety X to itself, the ten constant
sections to each other, and the residual curve C to itself [P].

## 2. The quartic cuts vanish at every zero [P, X]

With F(x) = f(t)/t = a0 + ... + a4 x^4 and m_i = S(J^2 t^(i+1)), S(h) = B(h, (s-(1-w)) g), let M be the 4x4 matrix of
round3.md and Q_L = det M. `quartic_cut.py` checks the polynomial identity M v = (combination of psi0, psi9),
v = (q1, q2, q3, 1), where psi0 = S(J^2 f) = -(form 7 - w form 6) and psi9 = S(J^2 q) is the left tail [X]. Since
v has last entry 1, Cramer's rule gives det M = (adj M)(M v) last entry, so Q_L lies in the ideal of the eight
central forms and the left tail [P]. (No a4 != 0 is needed for this.) Control: v with q3 replaced by q3 + 1 fails [X].
Q_R(f, g, w) := Q_L(g, f, 1-w) lies in the ideal of the central forms and the right tail by reflection [P].

On the chart, f5 = q4 != 0 and g5 = r4 != 0. f is not a monomial: if G != 0 then f1 = -G != 0 and f5 != 0; if
G = 0 then f2 = q1 = 1 and f5 != 0 [P]. Likewise g. So no zero lies on a constant section (t^j, g_j) or (f_j, s^j).

## 3. The central curve

### 3.1 Constant sections [X]
`cuts.py` computes, for f = t^j, the partner g_j killed by all eight forms for every w (a one-dimensional kernel,
independent of w), and the reflected partners f_j. The partners are (1,-14,56,-84,42), (1,-16,72,-120,66),
(1,-18,90,-165,99), (1,-20,110,-220,143), (1,-22,132,-286,1001/5). Q_L vanishes identically on the four sections
(t^j, g_j), j = 2..5 (and Q_R on the reflected ones): the norm must be taken over the moving part only, as ChatGPT does.

### 3.2 Finite fibres for every w != 0, 1 [X, new]
`fibre_finite.py`: for a ninth bilinear form l, D_l(w) is the 126 x 126 matrix of all 5x5 minors (in g) of five of
the nine forms, as quintics in f. A common projective zero of the eight central forms and l puts the quintic
Veronese vector of f in its kernel, so det D_l(w0) != 0 implies that the fibre over w0 misses the ample divisor
{l = 0} and is therefore finite [P]. I computed R_l(w) = det(D_l V) (V a constant invertible Vandermonde matrix)
exactly over Z for two random integer forms l (351 integer nodes plus 6 checks, exact interpolation): both have
degree 350 and factor as w^50 (w-1)^50 times an irreducible polynomial of degree 250; their gcd over Q is exactly
w^50 (w-1)^50 (`finite_gcd.py`, `logs/finite_gcd.log`) [X]. Hence the central fibre is finite for every w != 0, 1.
(This matches the degree-250 sections of last_pair README.)

Consequence [P]: a zero (f, g, w) with w != 0, 1 lies on a component of X of dimension >= 1 (eight equations in a
9-dimensional space) that is not contained in its fibre, hence dominates the w-line; it is not a constant section
(Section 2), so it lies on the residual curve C (the union of the other components).

### 3.3 Generic multiplicities and the moving degree [X, new]
`mk_localmult.py` / `localmult.sing`: local standard bases (Singular, local ordering) at the ten constant-section
points over the field Q(w) (w transcendental) and at w = 2 over Q: local multiplicity j at (t^j, g_j) and at
(f_j, s^j), j = 1..5, total 30. The fibre of eight (1,1)-forms on P^4 x P^4 has length 70 when finite, so the
moving part has generic degree 40 [P, X].

## 4. The norm modulo primes (own implementation)

### 4.1 Method
Per integer node w0 (2..2400) and prime p:
1. `mk_nodes_sing.py`: Singular computes a Groebner basis of the eight central forms in the affine chart
   h(f) = 1, k(g) = 1 (my own random h, k), the dimension of the quotient, and the multiplication matrices of the
   eight chart coordinates.
2. `fibre.py`: Y = y(f); lambda_j = Y at the ten constant points; accept the node iff the quotient has dimension 70,
   the constant points lie in the chart with distinct lambda_j, and Pi = prod (Y - lambda_j)^j has rank 40 with the
   same rank after one more factor of each (Y - lambda_j) (the lambda_j generalized eigenspaces have exactly the
   generic dimensions j). On the 40-dimensional image of Pi (the moving summand) compute det of Q_L (4x4 formula with
   commuting matrices), of Q_R, of y(f) and of z(g).
3. `reconstruct.py`: rational reconstruction of the four norms, with the a priori degree bounds below, and
   N_L = Norm(Q_L/(h^2 k^4)) D_h^2 D_k^4, N_R = Norm(Q_R/(h^4 k^2)) D_h^4 D_k^2, where D_h, D_k are the
   denominators of Norm(y/h), Norm(z/k).

**Lifting argument [P].** At an accepted node: the projective fibre mod p is finite of length 70 and lies in the
chart (a positive-dimensional component or a point outside the chart would add a positive contribution to the
Bezout number 70 of eight ample divisors, Fulton, Intersection Theory, Thm. 12.2); by properness the fibre over the
local ring Z_(p) is finite, contained in the chart, and (complete intersection of dimension 1, no component in the
special fibre) flat of rank 70, so the chart algebra is a free Z_(p)-module whose reduction is the computed
algebra. The char-0 constant-section multiplicities are >= j (generic values, Section 3.3, and semicontinuity) and
the mod-p ones equal j, so no char-0 moving point reduces onto a constant section, the factorization of the
characteristic polynomial of Y into constant and moving parts has coprime reductions, and the moving summand lifts
to a free Z_(p)-summand. Hence each computed value is the reduction of the char-0 norm at w0. The bounds:
the hyperplane degree of C is at most 175 = 35 * 5 (five central forms of w-degree 1; contributions of other
distinguished varieties are nonnegative, Fulton Thm. 12.2), the w-degree is 40, so deg N_L <= 2*175 + 4*175 + 4*40
= 1210 and the normalizer has degree <= 1050; Norm(y/h) has numerator and denominator degree <= 175. With 2399
accepted nodes (>= 1210 + 1050 + 1 plus 138 checks) bounded rational interpolation is unique, so the reconstructions
are the reductions of the char-0 rational functions. A denominator of full degree 125 shows that D_h is coprime to
D_y mod p, so it is the reduction of D_h. By Gauss's lemma the computed N_L is the reduction of the primitive
integer N_L up to a unit [P].

### 4.2 Results [M] (`logs/recon_*.log`)
At p = 1,048,573 and p = 2,147,483,647 (neither used by ChatGPT): all 2399 nodes accepted; Norm(y/h), Norm(z/k)
have exact degrees 125/125; Norm(Q_L/...) and Norm(Q_R/...) have degrees 910/750, with no mismatch on the check
nodes; **N_L and N_R are polynomials of degree 910**; **N_R(w) = c N_L(1-w)** (reflection, [M]; [P] from Section 1);
**gcd(N_L, N_R) = A^10 B^2**; N_L / (A^10 B^2) is coprime to A B; B is squarefree mod p. Also ord_0 N_L = 244,
N_L(1) != 0, D_h(0) D_h(1) D_k(0) D_k(1) != 0 (agrees with "244 reduce to w = 0" in quartic-certificate.md).
The multiplicity pattern of N_L mod p (factors of multiplicity 2, 4, 6, 10, ...) matches the boundary and contact
charges of round3.md.

**Controls [M].** A second chart choice (`central_alt.json`: different h, k, y, z) gives the identical monic N_L
at p = 1,048,573: the normalizers are correct. The first run with tight bounds (910, 750; 1799 nodes) gave the same.

### 4.3 Consequences [P]
deg N_L = 910 over Q (full degree mod p and the bound 910 from 2*125+4*125+4*40, or simply <= 1210). So the rational
gcd d of N_L and N_R reduces to a divisor of A^10 B^2 of the same degree: deg d <= 18. The multiplicity of the
irreducible B in N_L over Q is <= 2 and that of A is <= 10 (Gauss).

## 5. Charges and endpoints

### 5.1 Charges [X] (exact orders, own methods)
- `charges_smooth.py A|B`: the dependent (1,3) shape f0 = w^2 t - 5w t^2 + 5t^3 (from the recurrence of README
  Section 6) has a one-dimensional partner kernel over K = Q[w]/(A) and over K = Q[w]/(B) (B irreducible over Q,
  B(1-w) = B(w)); the central curve is smooth there (Jacobian rank 8 in nine affine coordinates); the branch is
  solved as a power series in a uniformizer, and **Q_L has order exactly 2** along it, at w = 1/2 and at the roots
  of B (`logs/charges_smooth_*.log`).
- `charges_monomial.py 5 1/2 17`: at the constant-section point (t^5, g_5) over w = 1/2, seven of the eight forms are
  solved by the implicit function theorem; the eighth becomes x^5 S(x, e) (no term x^k e^m, k < 5, to total degree
  17; consistent with the generic multiplicity 5); S(0,0) = 0, dS/de(0,0) = 1/472500, so the moving branch is
  smooth with uniformizer x; **Q_L has order exactly 8** on it (known to x^11). Controls with the same program:
  j = 4 at w = 7/9 gives 6, j = 3 at w = 6/7 gives 4, as in round3.md.

So ord_{1/2} N_L >= 2 + 8 = 10 and ord_beta N_L >= 2 at every root beta of B [P, X]; with Section 4.3,
A^10 B^2 divides N_L exactly, and by reflection (A(1-w) = -A(w), B(1-w) = B(w)) also N_R; hence
**gcd_Q(N_L, N_R) = A^10 B^2** [P, X, M], and the orders 10 and 2 are attained exactly, so **every zero of Q_L on C
over A B = 0 is one of these three points**. The (1,3) point has f5 = 0; the monomial t^5 is not of the form
(t - G) q with q1 = 1 (Section 2). Neither is on the chart [P].

### 5.2 Endpoint fibres [X] (own determinants)
`endpoint_det.py`: at w = 1 the eight central forms and the left tail are bilinear in q (P^3) and g (P^4) with
coefficients of degree <= 1 in G. Eliminating q by 4x4 minors gives a 126 x 70 matrix M(G); a common zero puts the
quartic Veronese vector of g into its kernel [P]. For two random 70 x 126 integer row combinations the exact
determinants have degree 246 and their gcd over Q is **G^20 (G-1)^18 P2 P3^2 P4^2 P5^2** with P2 = 66G^4-120G^3+72G^2
-16G+1, P3 = 99G^4-165G^3+90G^2-18G+1, P4 = 143G^4-220G^3+110G^2-20G+1, P5 = 1001G^4-1430G^3+660G^2-110G+5, identical
to quartic-certificate.md. At w = 0 the left-tail matrix is identically singular (the left system is degenerate
there), so I used the right tail (reflection, as ChatGPT does), computed directly: the same gcd in H.
`endpoint_roots.py`: at every root (exact arithmetic in Q[G]/(phi)), test whether guard monomials lie in the row
space of M(G*) (q eliminated) or of the 126 x 56 matrix N(G*) (g eliminated by 5x5 minors). Results: see 5.3.

### 5.3 Per-root endpoint results
Every root of the gcd is excluded, at w = 1 (left tail) and at w = 0 (right tail, same table with G replaced by H)
[X] (`logs/endpoint_roots_w1.log`, `logs/endpoint_roots_w0R.log`):

| Root | rank of M(G*) / N(G*) | Guard monomials in the row space | Contradiction |
|---|---|---|---|
| G = 0 (multiplicity 20) | 63/70, 49/56 | q1^a q4^(5-a), a = 1..4 | q1 q4 = 0, but q1 = 1, q4 != 0 |
| G = 1 (18) | 61/70, 47/56 | g1 g5^3, g2 g5^3 | g1 = g2 = 0 (g5 != 0): H = 0 and g2 = r1 = 1 |
| roots of P2, P3, P4 | 69/70, 55/56 | g5^4 | g5 = r4 = 0 |
| roots of P5 | 69/70, 55/56 | g1 g5^3, g2 g5^3 | as for G = 1 |

These are the same contradictions as in quartic-certificate.md. Independent cross-check [X]: Singular standard bases of
the eleven generators with w = 1 and G a root (over Q for G = 0, 1, over Q[a]/(P_k) for the quartics), and with w = 0
and H a root, are all {1} (`endpoint_roots_gb.sing`, `logs/endpoint_roots_gb.log`, seconds each). msolve modulo
65,521 gives the unit basis for the full w = 0 and w = 1 systems in under a second [M].

## 6. Explicit certificate: not obtained

- Singular 4.4.1 `std` of the eleven generators modulo 32,003: not finished in 1 h (stopped by its time limit,
  about 1.3 GB). `lift` modulo 32,003: not finished in about 1.5 h (5.5 GB resident), stopped by me. msolve (current-source build)
  modulo 65,521: unit basis in 75 s [M]; its F4 run reaches degree 7 with matrices up to 15,013 x 15,662.
- Affine Macaulay matrices modulo 65,521 (`macaulay_test.py`): 1 is not in the row space of the products of
  degree <= 6, 7, 8 (rank 9,368 of 9,438 rows at degree 8). So a cofactor identity needs degree >= 9; at degree 9 the
  dense matrix (about 28,000 x 92,000) exceeds what I tried. For the endpoint system w = 1 (nine variables), also
  not at degree <= 7 (rank 11,246 of 11,726 rows at degree 8, 1 not in the row space).
- Singular over Q for the endpoint systems w = 0, 1 (std, then lift): `std` not finished in 1 h (0.5 GB), stopped
  (the per-root standard bases of 5.3 suffice for the proof).
- Deletion controls [M]: removing the right tail, or the left tail, gives a Groebner basis modulo 65,521 with 2545,
  resp. 2533 elements (not the unit ideal) (`logs/ms_no10.out`, `logs/ms_no9.out`), as expected since each one-sided
  system has solutions (ChatGPT's mod-19 witnesses).

## 7. What the result rests on

Quoted, not checked here: the A2 setup (README Sections 6-10, last_pair README): that a physical candidate gives a zero
of these eleven polynomials (necessity of the eight central forms and of the two common-quartic tails; the
normalizations q1 = r1 = 1 and q4 r4 != 0 from G H f1 g1 f5 g5 != 0). Everything inside the eleven-generator chart
is checked above. Theorems used: Fulton, Intersection Theory, Thm. 12.2 (nonnegativity of contributions for
globally generated line bundles), used in the lifting argument and the degree bound 175; standard facts on finite
flat morphisms and Gauss's lemma.

Corrections to ChatGPT's text: none of substance. Wording: "eleven-generator unit certificate" is an emptiness proof
plus the Nullstellensatz, not an explicit certificate (as the first check also says). The finiteness of the central
fibres for w != 0, 1, quoted by ChatGPT and by the first check, is now verified [X].

## 8. Comparison with the first check (read after the work above)

Check A (`o14_round4_a`) regenerated the generators and checked the logic, but obtained the quantities of (c)
(norm at 65,537, charges, endpoint determinants) by rerunning ChatGPT's programs [R]. This check recomputes all of
them with independent code and partly different methods (Groebner fibre algebras instead of the 126-square pencil;
rational reconstruction with self-computed normalizers instead of ChatGPT's hyperplane determinants; exact orders by
implicit-function series and number-field arithmetic; own projected determinants at the endpoints), at two other
primes. Results agree. Check A also failed to obtain an explicit identity (Singular over Q, 1.5 h).

## 9. Files and reproduction

Scripts (this folder): `forms.py`, `cuts.py`, `compare_json.py`, `reflect_central.py`, `quartic_cut.py`,
`write_inputs.py`, `gen_central.py` (writes `central.json`), `central_alt.json`, `mk_localmult.py`,
`mk_nodes_sing.py`, `fibre.py`, `run_nodes.sh`, `reconstruct.py`, `fibre_finite.py`, `finite_gcd.py`,
`charges_smooth.py`, `charges_monomial.py`, `endpoint_det.py`, `endpoint_roots.py`, `mk_endpoint.py`, `mk_sing.py`,
`macaulay_test.py`; inputs `gens11.txt`, `gens_w0.txt`, `gens_w1.txt`, `ms_*.ms`, `*.sing`. Logs in `logs/`.
Requirements: Python 3 with SymPy 1.14 and python-flint 0.9, Singular 4.4.1, msolve (current source).
Example: `./run_nodes.sh 1048573 2 2400 p1` (with SINGULAR, PYTHON set), then
`LOOSE=1 python reconstruct.py 1048573 nodes_p1.out`. Costs: about 0.2 s per node and prime (Groebner basis plus
linear algebra), 2 minutes per 900 nodes on one core; each exact determinant run (`fibre_finite.py`,
`endpoint_det.py`) 10-20 minutes on one core; all jobs under 1 GB resident except the Singular/Macaulay
certificate attempts (up to about 5 GB).

## 10. Should it be committed

Yes: CHECK.md, the scripts, `central*.json`, the input files and `logs/`. No large files.
