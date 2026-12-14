# Check B: uniform treatment of the nine B–B pairs (sources I-alpha, I-beta, II-alpha)

Date: 2026-12-14. Independent check B of ChatGPT's proposal in `cgpt/order14-24/simplifications/README.md`,
section "Nine B–B pairs". Verdicts per claim are in [CHECK.md](CHECK.md). Labels: [P] proved here by hand,
[X] exact computation, [M] modulo a prime, [Q] quoted (location given).

## Notation

Source curve C(a, b) = 0: the irreducible rational plane curve of the source, in coordinates (a, b) = (D, T)
for I-alpha (D, T = normalized double and simple bridge node), (X, D) for I-beta and (k, D) for II-alpha
(X = normalized beta node, k = opening-II pencil ratio). "Moving curve" = the smooth projective normalization
of C. On it, deg g = degree of the pole divisor of a rational function g; d_a = deg a, d_b = deg b; c = scale;
n_j (0 <= j <= 6) = normalized moments, theta = n_0; physical moments m_j = c^j n_j; U_j = c^(j-1) n_j;
[U] = [U_1 : ... : U_6], d_f = deg[U] (degree of the projective moment vector); w = cT; tau = the reflected
trace determinant det(bI - xL) of round 6; H(a), U(a, b) = the integer certificate of tau U = H(a) C_b;
P, Q = the two scale equations (degrees 6 and 7 in c); bidegree (r, s) = (degree in a, degree in b).
h = det[U, M, lU, lM, HU, HM] is the round-nine pairing determinant (round-nine notation; its H is an operator,
not the certificate H).

## What was done (own code in `code/`, logs in `logs/`)

1. **Moment forms** (`moments.py`) [X]. With B(g, h) = int_0^1 g h, f = sum_{i=1..6} f_i t^i and
   m_j = B(Jf, (1-t)^j): the matrix i! j!/(i+j+2)! is confirmed; theta = A.m with
   A = (54, -675, 3300, -7425, 7722, -3003); kappa f_1 = B.m with B_j = -j A_j; Jf(1) - kappa f_1 = G.m with
   G_j = 54 A_j + (j+1) A_{j+1}. The identity m_j(D_z f) = j(1-z) m_{j-1} - (j+2) m_j (j >= 1) and its j = 0
   endpoint form are checked with an explicit K (degree-8 polynomial with K'(0) = K(1) = 1, B(K, 1) = 1/56,
   B(K, (1-t)^j) = 0 for 1 <= j <= 6).
2. **The six moment rows** (`sources.rows_check`) [X]: m_j((D_y + 1)(D_z f + s f) - beta f), with 1 - y = cD,
   1 - z = cT, equals c^j times the recurrence rows of `bb/README.md` (j = 2..6) and c times its j = 1 row.
3. **Scale equations, derived from these rows** (`sources.py`, `bidegrees.py`) [X]. I-alpha: n_j = j(j-1)
   (j = 3..6); rows 5, 6 give s, beta; rows 4, 3, 2 give n_2, n_1, theta; P = theta - A.(c^j n_j), Q = row 1.
   I-beta and II-alpha: the five-tuples n_2..n_6 from parent README Section 3 (I-beta: v_{j+1} = X v_j + j H,
   2v_6 - 6v_5 + 5v_4 = 0; II-alpha: j(k^(j-1) - k^3(6k^2 - 15k + 10))); rows 4-6 solved by signed cofactors
   (t, s0, b0, e), content removed (200 X^4 resp. 3600 k^7 (k-1)^3); rows 3, 2 give n_1, theta.
   Primitive parts with respect to c:

   | Source | P: c-degree, bidegree | Q: c-degree, bidegree | [n_1..n_6] cleared | (t, e) |
   |---|---|---|---|---|
   | I-alpha, (D, T) | 6, (4, 3) | 7, (6, 4) | (2, 2) after multiplying by D^2 T^2 | T is a coordinate |
   | I-beta, (X, D) | 6, (13, 6) | 7, (18, 9) | (8, 3) | (5, 2), coprime |
   | II-alpha, (k, D) | 6, (13, 6) | 7, (18, 9) | (8, 3) | (5, 2), coprime |

   Positive controls [M]: P and Q vanish modulo 1009 at the recorded places (D, T, c) = (2, 802, 320),
   (X, D, c) = (3, 28, 559), (k, D, c) = (3, 33, 440) of `bb/README.md`; P is nonzero at c + 1 (negative control).
4. **Coordinate and scale degrees from our equations** (`degab_control.py`, `degc_control*.py`) [M], modulo
   1,000,003, two generic values each. Fixing one coordinate and eliminating c (formal degrees 6, 7), the roots
   that move with the fixed value number 18 and 36 for I-alpha (= deg D, deg T), and 56 and 94 for I-beta and
   II-alpha. The excess 2 and 4 is the curve E = 0 of bidegree (4, 2) on which both leading c-coefficients
   vanish (E^2 divides both; c = infinity there; `logs/zero_scale_component.log`), so the source curve gives
   54 and 90, as in FINDINGS 236. Fixing c = c0: I-alpha, the intersection number 34 of P_c0, Q_c0 is attained,
   but only 18 intersection points lie on C (the others sit at D = 0, 1, 5/3, 11/7 with multiplicities 9, 4, 2, 1);
   I-beta and II-alpha, Res_D(P_c0, Q_c0) has degree 219 <= 225 and exactly 72 moving roots. So the bounds
   34 and 225 hold with the known exact values deg c = 18 and 72 (FINDINGS 236, 240).
5. **The round-nine objects are source independent** (`lemma_check.py`) [X]: with U_j = c^(j-1) n_j, w = cT,
   d = cD, V = M + (s - 2)U, the rows d lV = (J+1)V + beta U are exactly c^(j-1) times our moment rows
   (j = 1..6) once theta = A.m; the identities lM = wHU - (J-1)lU + (B.U)e_1 and JM = wPU - J^2 U used in
   the pole-of-w transformation hold identically. h is nonzero modulo 1009 at the three recorded places [M]
   (values 134, 17, 787), consistent with the generic rank assertions (FINDINGS 236).
6. **Certificate degrees** (`identity_degrees.py`, run on the identity files of the round-5 runs) [X]: I-alpha
   deg H = 439, deg_D U = 477, deg_T U = 17; I-beta 2409, 2501, 53; II-alpha 2341, 2433, 53. SHA-256 of the
   files equal those in `realization/one_more/order14_24_round5_runs/NOTES.md`.
7. **Accepted fibres** (`count_fibres.py`) [X, counting files]: I-beta 3,876 in 388 range files tiling
   [0, 3880), skipped 2/1, 1/2, 7/4, 5/2; II-alpha 3,806 in 381 files tiling [0, 3810), skipped 2/1, 1/2, 3/2,
   5/3; zeros = 54 x fibres in every file. I-alpha 1,196 [Q] (`order14_24_round5_runs/results/run_logs.txt`;
   FINDINGS 213 check A verified the identity on 1,336 fibres with its own code).
8. **Bound arithmetic** (`arith.py`) [X]: every number in claims 3 and 5 recomputed from items 3, 4, 6, 7.
9. **Control on the trace bound, I-alpha** (`degtau_ia.py`) [M]: tau = H C_T / U on C; for two random lambda,
   Res_T(C, lambda U - H C_T) (degree 9,164, interpolated from 9,207 points modulo 2^31 - 1) has a common
   part of degree 8,698 and 466 simple moving roots. So deg tau = 466 modulo this prime (if the moving points
   have distinct D), far below the claimed 5,214 and the round-5 bound 11,700.

## Proof of claim 2 (own write-up) [P]

Let P, Q in Q[a, b, c] vanish on the moving curve, with bidegrees at most (r, s) and (u, v) in (a, b), and
assume the map (a, b) from the normalization to C is birational (generic uniqueness of the scale) and c is
nonconstant. Remove from P, Q their contents in Q[a, b]; the primitive parts still vanish on the curve (the
contents are nonzero there) and have bidegrees at most (r, s), (u, v). They are coprime in Q[a, b, c]: a common
factor of positive c-degree would kill Res_c, which is nonzero (it contains C). Hence V(P, Q) in A^3 has no
two-dimensional component, so for all but finitely many c0 the affine plane curves P(., ., c0), Q(., ., c0) are
coprime and keep their full degrees in a and in b. Their bihomogenizations on P^1 x P^1 (classes rH_1 + sH_2
and uH_1 + vH_2, with H_1 H_2 = 1, H_i^2 = 0) then have no common component (a common component would be the
closure of an affine common factor or a line at infinity, excluded by the full degrees), so they meet in at most
rv + su points. Every point of the normalization with c = c0 maps to such a point (the bihomogenized equations
vanish identically on the curve, also at points over a = oo or b = oo). In characteristic 0 a generic fibre of c
has deg c distinct points, and for generic c0 it avoids the finitely many points where the map to C is not
injective. So deg c <= rv + su. If c is constant, deg c = 0. No counterexample exists under these hypotheses;
the needed hypotheses are (i) P, Q vanish on the moving curve, (ii) Res_c of the primitive parts is nonzero,
(iii) the plane map is birational. Isolation of the generic fibre is a consequence of (ii), not an extra input.

## Proof notes for claims 4-5 [P]

Pole bound for tau: at a place, normalize U to be integral with a unit entry (h_loc = pi^(-6m) h); if w is
regular all six rows of h are regular; if w has a pole, replace M by M - wlU = -JU, divide lM by w, multiply
the HU, PU rows by w and divide HM, PM by w: by item 5 the new rows are regular modulo the constraint rows and
the determinant becomes h_loc / w. The round-6 adjugate estimate (p_tau <= 3 x order of det of the derivative
pairing on regular bases; L unchanged by simultaneous column operations) and the block factorization of the
stacked determinant give p_tau <= 3(v(h_loc) + max(0, -v(w))). Summing, with sum v(h) = 0 (h nonzero) and
sum (-min_j v(U_j)) = deg[U]: deg tau <= 3(6 deg[U] + deg w) [P, given the quoted adjugate estimate and the
regular local projection S = E - LF of round 6, FINDINGS 229, 242]. Then deg[U] <= m_a d_a + m_b d_b + 5 deg c
for the moment bidegree (m_a, m_b) (each U_j = c^(j-1) n_j, j - 1 <= 5), and deg w <= deg c + deg T with
deg T = d_b (I-alpha) or deg T <= 5 d_a + 2 d_b (cofactor pair of bidegree (5, 2)).
Residual: a monomial a^i b^j has pole divisor at most i(a)_oo + j(b)_oo, deg_b C_b = d_a - 1 and
deg_a C_b <= deg_a C = d_b (C of bidegree (d_b, d_a) in (a, b)), so the residual tau U - H C_b has pole degree
at most deg tau + d_a max(deg_a U, deg H + d_b) + d_b (d_a - 1) when deg_b U <= d_a - 1. Each accepted fibre
gives d_a distinct zeros at which tau is regular (unit denominators, squarefree full-degree fibre).

## Remarks

- The new trace bound for I-beta and II-alpha (34,911) is weaker than the round-6 bound 23,814, which used
  deg c = 72; the gain is that deg c <= 225 needs no elimination. The round-6 formula 9(2 d_f + deg w) with the new
  deg c would also suffice: 9(2*1827 + 675) = 38,961, residuals 178,785 and 175,113 < 209,304 and 205,524; for
  I-alpha 9(2*278 + 70) = 5,634, residual 14,832 < 21,528. So the round-nine lemma is not essential; either
  checked pole estimate closes the count.
- Margins: I-alpha needs 801 accepted fibres, I-beta 3,236, II-alpha 3,168.
- Res_c(P, Q) at the formal degrees contains, besides C and guard lines, the curve E of bidegree (4, 2) where
  both leading c-coefficients vanish (c = oo). It plays no role in the bound (finite c0).

## Reproduction

Laptop (seconds): `cd code; python3 moments.py; python3 bidegrees.py rows; python3 bidegrees.py Ia|Ib|IIa`
(writes `logs/scale_*.pkl`); `python3 lemma_check.py; python3 degc_control.py; python3 degab_control.py Ia;
python3 arith.py`. Workstation (under 2.5 minutes each, at most 90 MB): `python3 degc_control_b.py Ib|IIa`,
`python3 degab_control.py Ib|IIa`, `python3 identity_degrees.py FILE.identity`,
`python3 count_fibres.py VERIFY_DIR Ib|IIa 54`, `python3 degtau_ia.py ia.json Ia.identity` (identity files and
verifier outputs of `realization/one_more/order14_24_round5_runs/`; `ia.json` from `cgpt/order14-24/bb/`).

## Independence and what was not derived

Own code only; no ChatGPT code was run or imported, and `bb/systems.json` was not used. Data read: the
identity files and verifier outputs of the round-5 runs, and the curve C in `bb/ia.json` (only in the I-alpha
controls of items 4 and 9). Taken from the sources without re-derivation [Q]: the opening classification (the
I-alpha normalization n_j = j(j-1), the I-beta and II-alpha five-tuples, parent README Section 3 and
`bb/README.md`); the round-6 adjugate estimate and regular local projection (FINDINGS 229, 242); generic
uniqueness of the scale and irreducibility of C (FINDINGS 213, 236, 242); the exact verification of the identities
on the accepted fibres (FINDINGS 213, 229, 236).
