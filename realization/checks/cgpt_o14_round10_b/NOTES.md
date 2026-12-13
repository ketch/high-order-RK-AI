# Notes: check B of ChatGPT's round 10, ordinary II-beta / II-beta (order 14, 24 stages)

Checker B (independent recomputation), 2026-12-13. Verdicts: `CHECK.md`. This file: method, results with labels,
reproduction, what is open. We did not look at `realization/checks/cgpt_o14_round10_a/`.

Labels: [X] exact computation over Q or a number field; [M] computation modulo a prime (evidence for the
characteristic-0 statement, not proof); [P] our own argument; [Q] quoted input. "ChatGPT" refers to the files in
`cgpt/order14-24/bb/round10/` (read; none of its code was run or imported; its data files `centres.json`,
`main.json`, `cn.dat`, `ct.dat`, round-7 `boundary.json` and the round-8 input `iib` were read as data only, to
choose sample points, and every sample point was then checked on our own curve).

## Notation

k, X: opening parameter and node; D, T: normalized double and simple nodes; c: physical scale; s, beta: the local
constants; n_1..n_6: primitive opening moments; E = E_0 + E_1 D + E_2 D^2 + E_3 D^3: the node cubic; u: the
denominator of T = t(D)/u(D), s = sg(D)/u(D), beta = bb(D)/u(D); delta = k(6X^2 - 15X + 10) - 4X^3 + 9X^2 - 5X;
C(k, X): the moving plane curve (round 8, bidegree (324, 420)); tau: the reflected trace; for a place,
v(.) is the order in the local parameter of the place (normalized valuation), e the ramification over the base and
d the absolute residue degree. The round-10 determinant is
h = det[U, M, lU, lM, HU, HM] with U_j = c^(j-1) n_j, M_j = j cT U_(j-1) - j U_j, U_0 = A.U, M_0 = A.M,
(lV)_j = j V_(j-1), (HV)_1 = G.V, (HV)_j = j(j-1) V_(j-2), A = (54, -675, 3300, -7425, 7722, -3003),
G_j = 54 A_j + (j+1) A_(j+1). p_tau = max(0, -v(tau)). Inequality (1) of the README: 3 v(h) - p_tau >= 3b - p.

## Code (all in `code/`)

Reused unchanged from our earlier checks (team code, not ChatGPT's): `core.jl`, `iib7.jl`, `iibtest.jl`, `dual.jl`,
`ps.jl` (Laurent series with precision tracking), `puiseux.jl` (exact Newton-Puiseux trees), `branchseries.jl`
(series of D, T, s, beta, c and our tau along a branch), `aberth.jl`, `loadC.jl`, `setup.jl` (our polynomials) from
`realization/checks/cgpt_o14_round8_b/code/`, and `src_own.jl` from `realization/checks/o14_bb_inputs_b/code/`.
`setup10.jl` is `setup.jl` without its `include` line. New:

- `polycmp.jl`: compares the 23 polynomials of ChatGPT's round-8 input `iib` with our own derivation.
- `branch10.jl`: exact Puiseux branches of C at a chosen point (base k* a root of an irreducible polynomial over Q, or
  infinity; X* in Q(k*) or infinity) and, along each branch, the orders of X, E_3, n_6, D, u, T, c, s, beta, delta,
  the order of h (direct 6 x 6 determinant of Laurent series with least-order pivoting, our primitive n_j) and of tau.
- `modbranch.jl`: the same over F_p at F_p-rational points (only F_p-rational edge roots are followed).
- `rescount.jl`, `rescount2.jl`: resultants and leading forms of C modulo 1,000,003 (divisor counts, below).
- `points.jl`, `points2.jl`, `points3.jl`, `points4.jl`: sample points (from ChatGPT's supports at 1,000,003, or from
  our own resultants at other primes); `json2txt.py`, `bnd2txt.py` convert ChatGPT's JSON data to text.
- `pureid.jl`: the identities modulo delta.  `deg72.jl`: the degree-72 bound with our own source equations.
- `compare.py`: matches our exact Newton-group results with ChatGPT's log.
- `run.sh`, `seq.sh`, `modrun.sh`, `launch.sh`: workstation launchers.

## 1. Input polynomials (polycmp.jl, log `logs/polycmp.log`) [X]

ChatGPT's `iib` (SHA-256 2ccc3c90..., as enforced by its run_all.sh) against our own derivation (setup.jl):
n_j(iib) = n_j(ours)/120 for all j (the same constant); the numerators of T, s, beta and u agree with ours up to the
common constant -1/1728000; the cubic E(iib) equals our cubic divided by its D-content k X delta/6, up to a constant
(setup.jl's `B.E` still carries that content; branch10.jl divides it out). gcd of the n_j over Q[k, X] is 1. Since
all orders of h use the same n_j up to a constant, our v(h) is the README's v(h).

## 2. Newton groups, exact (branch10.jl; logs `logs/branch/*.log`; comparison `logs/compare.log`) [X]

Exact Puiseux trees on our curve C (identical to ChatGPT's curve, FINDINGS 237) at k* in {0 (X* = 0, 5/4, 1, 9/4,
-11/9), 1 (X* = 1, infinity), 2 (X* = 0, 4), infinity (X* = 1, infinity), 3/2 (X* = 0, 2), 5/3 (X* = 0, 5/2),
roots of 6k^2-7k-6 (X* = 5k/3), 22k^3-23k^2-11k-13 (X* = (11k-1)/7), 18k^2-17k-17 (X* = (9k-1)/6), the two quartics
v and z (X* = 0), q = 6k^2-15k+10 (X* = k)}. At every point the sheets of all leaves add up to the multiplicity of X*
in the fibre ("sheets accounted"). Our tree strings coincide with ChatGPT's (without its root values). On every leaf
with field degree at most 16 (12 at k = 0 and infinity, 8 at q) we computed the ten orders, v(h) and v(tau) with
exact Laurent series over the leaf field, with the local identity checked to precision.

RESULT (compare.py, `logs/compare.log`): of ChatGPT's 78 Newton groups, **64 agree** with our exact data in all eight
listed orders, v(h) and v(tau), **none disagrees**. In three of the 64 one of our values is only a lower bound at
the precision used (u at zeroX12 and inf4, tau at oneX9) and is consistent with ChatGPT's exact value (oneX9's
tau = 22 was confirmed by check B of round 8 at relative precision 160). Not computed exactly by us (14): oneX1
(field degree 32), q1 (20), q6 (10), zeroX1, zeroX5 (series not finished), and the number-field bases p35 (4 groups),
p45 (4) and z (1), whose initial Taylor tables in our code were too slow. Of these, p35 and p45 (all eight groups), q1,
q6 and z agree with ChatGPT's data modulo primes (Section 4); the tree structure of q1, q6 and oneX1 is exact
(`logs/branch/q.log`, `oneX.log`). Not checked by us at all: oneX1's orders, zeroX1, zeroX5. The exact runs for
zeroX, p35, p45, z, q (q7 at higher precision) and the j and r tree-structure runs were stopped unfinished; their
partial logs are kept.

## 3. Divisor counts from resultants modulo 1,000,003 (rescount.jl, rescount2.jl; logs `logs/rescount*.log`) [M]

For a polynomial f(k, X), ord_{k0} Res_X(C, f) = sum over the places above k0 (X finite) of v(f) when the leading
coefficients do not vanish at k0, and similarly with the roles of k and X exchanged [P]. Results:

1. lc_X(C)(k) = const (k-1)^6 * xxf * xxi, with ChatGPT's xxf (212) and xxi (70) supports, squarefree: the X-poles at
   finite k are 6 at k = 1 (one2, one3) and 282 simple poles (the xx chart). With the 132 at k = infinity this is 420.
2. lc_k(C)(X) = const (X-1)^6 * kif: the k-poles with finite X are 6 over X = 1 (infX1, infX2) and the 185 simple
   ones of ki.
3. Top form of C along k ~ X: H(y) = const y^194 (2y-3)^78 * kxf * kxi (35 + 17 = 52), y = X/k: 194 = 185 + 6 + 3
   (ki, infX, inf1), 78 = 36 + 24 + 6 + 6 + 6 (inf4..inf8), so all 324 sheets over k = infinity are the listed ones.
4. R_E3(k) = Res_X(C, E_3), degree 4818: simple part = ChatGPT's ed (1462) times di (418); multiplicities k: 960,
   k-1: 342, 6k-5: 108, 2k-3: 396, 9k^2-23k+15: 396, q: 98, j = 18k^3-39k^2+25k-3: 48; nothing else. Each equals the
   sum of the listed E_3 orders at that base (e.g. k = 0: 276 (zero) + 396 (zeroX) + 288 (origin) = 960; k = 1:
   108 (onef) + 234 (oneX) = 342; q: 38 (Newton) + 40 (Aq) + 20 (Cq) = 98 per root; j: 24 + 12 + 12 = 48 per root).
   The positive E_3 orders add to 4818, the negative ones to -4818.
5. R_n6(k) = Res_X(C, n_6), degree 2844: simple part = ChatGPT's ns (423); k: 1388 (= 438 + 434 + 36 + 480 from
   zero, zeroX, z1..z3, origin), k-1: 108, k-2: 157, 6k-5: 108, 2k-3: 180, 3k-5: 48, 9k^2-23k+15: 132 per root,
   cn: 3 per root (arc1 + arc5), and the factors of multiplicity 9 (total degree 5 = p35 + p45) and 12 (total
   degree 8 = v + z), all equal to the listed n_6 orders.
6. N(X) = Res_k(C, delta), degree 1278: 264 simple roots (the "other pure" zeros: all simple, at distinct X),
   multiplicity 6 at 15 X-values of degrees 2, 4, 9 (Bpure: 6 branches, v(delta) = 1), multiplicity 12 at 8 X-values
   of degrees 2, 6 (Cpure: v(delta) = 2), X = 0: 228 (zero + origin), X = 1: 36 (z1), X = 2: 132 (bXf + bX2),
   X = 5/4: 168 (zeroX), 3X^2-7X+5: 132 per root (r0f, r1f). This is the delta column exactly.
7. Res_X(C, E_0): ChatGPT's dz support (degree 21) has multiplicity 6 (21 centres, 6 places each, v(D) = 1).
   Res_X(C, Res_D(E, t)): tz (52) multiplicity 6, uc multiplicity 1. Res_X(C, Res_D(E, u)): uc 1, ti 1.
   (For t and u the resultant also sees the two other roots of the cubic, so only these multiplicities are tested.)
8. At p = 1,000,037 and 1,000,187: R_n1 = Res_X(C, n_1) has a part of multiplicity 2 and total degree 80 (the round-7
   group with n_1 = 0, n_2 != 0).

## 4. Local data modulo primes at sample points (modbranch.jl; logs `logs/mod*.log`) [M]

Primes 1,000,003 (ChatGPT's supports), 1,000,037, 1,000,187, 1,000,231, 1,000,249, 1,000,313, 1,000,367 (our own
supports from Section 3, or fixed bases). At every sample point our own code checks that (k*, X*) is on our curve,
builds the branch, finds exactly one source solution (D, T, s, beta, c) and computes the orders, v(h) and v(tau).
Results (each line: orders X E3 n6 D u T c s beta delta; v(h); v(tau); all agree with the README tables, and in each
case 3 v(h) - p_tau = 3b - p, the equality that the sharpness argument says must hold):

| Family | Points | Orders | v(h) | v(tau) | b (README) |
|---|---:|---|---:|---:|---:|
| ed (E3 = 0) | 3 | 0 1 0 0 0 0 0 0 0 0 | 0 | 0 | 0 |
| di (E3 = 0, D pole) | 3 | 0 1 0 -1 -2 0 0 0 -1 0 | 2 | 0 | 2 |
| uc | 1 | 0 0 0 0 1 0 0 0 0 0 | 0 | 0 | 0 |
| ns | 4 | 0 0 1 0 0 0 0 0 0 0 | 0 | 0 | 0 |
| ti | 2 | 0 0 0 0 1 -1 0 -1 -1 0 | -1 | 0 | -1 |
| tz | 1 | 0 0 0 0 0 1 0 0 0 0 | 0 | 0 | 0 |
| dz (D = 0) | 2 | 0 0 0 1 0 0 0 0 0 0 | 0 | 0 | 0 |
| ordinary poles (main.json) | 2 | all 0 | 1 | -3 | 0 (unlisted) |
| af, onef | 5 | 1 2 2 0 1 0 0 0 0 0 | 12 | 0 | 12 |
| bXf, r0f/r1f | 11 | 0 3 1 0 3 0 0 0 0 1 | 6 | 0 | 6 |
| xxf | 2 | -1 -6 -4 0 -7 0 0 0 0 -3 | -24 | 0 | -24 |
| xxi | 1 | -1 -6 -4 -1 -9 0 0 0 -1 -3 | -22 | 0 | -22 |
| ki | 2 | 0 -9 -4 0 -7 0 0 0 0 -1 | -24 | 0 | -24 |
| kxf | 2 | -1 -12 -7 0 -11 0 0 0 0 -3 | -42 | 0 | -42 |
| kxi | 1 | -1 -12 -7 -1 -13 0 0 0 -1 -3 | -40 | 0 | -40 |
| Aj | 8 | 0 1 0 0 0 0 0 0 1 0 | 3 | 0 | 3 |
| Bj | 14 | 0 1 0 0 1 0 0 0 0 0 | 3 | 0 | 3 |
| Cj | 8 | 0 2 0 0 3 0 0 -1 -1 0 | 2 | 0 | 2 |
| Aq | 4 | 0 2 0 0 0 0 0 0 2 0 | 6 | 0 | 6 |
| Cq | 8 | 0 2 0 0 3 0 0 -1 -1 0 | 2 | 0 | 2 |
| q1 (credit rule, l = 1) | 4 | 0 1 0 0 1 0 0 0 0 0 | 3 | 0 | 3 |
| Bpure | 1 | 0 0 0 0 1 0 0 0 0 1 | 3 | 0 | 3 |
| Cpure | 4 | 0 0 0 0 3 0 0 -1 -1 2 | 2 | 0 | 2 |
| other pure (delta = 0) | 5 | 0 0 0 0 0 0 0 0 1 1 | 3 | 0 | 3 |
| arc1 (cn) | 5 | 0 0 1 0 0 1 -1 0 0 0 | -15 | -2 | -15, p = 2 |
| arc5 (cn) | 5 | 0 0 2 0 0 5 -1 0 0 0 | -18 | 0 | -18 |
| arc6 (ct) | 7 | 0 0 0 0 0 6 -1 0 0 0 | -21 | -2 | -21, p = 2 |
| arc0 (s = 11) | 11 | 0 0 0 0 0 0 1 0 0 0 | 18 | 0 | 18 |
| scale zero, 110 of the 122 | 2 | c = 1, others 0 | 9 | 2 | 9 |
| scale zero, 80 (n_1 = 0) | 4 | c = 1, m = 1 | 11 | 2 | 11 |
| scale zero, 24 | 6 | c = 1, m = 2 | 15 | 2 | 15 |
| scale zero, cubics s = 7, 9 | 4 | c = 1 | 10 | 2, 3 | 10 |
| Newton groups p35, p45 (8 groups), p46, q1, q2, q4, q5, q6, q7, z (quartic), bX2, inf1 | | as ChatGPT's log | | | |

(The ordinary points have b = p = 0 and v(h) = 1, p_tau = 3: the equality 3 v(h) = p_tau at an unlisted place.)
Not sampled: the 12-branch part of the 122 scale-zero group (no F_p roots of its support at 1,000,003); for uc, ti
and tz we used only ChatGPT's supports (checked to lie on our curve). Per-prime summary: `logs/mod_summary.txt`.

## 5. Identities modulo delta (pureid.jl, log `logs/pureid.log`) [X]

With k = (4X^3 - 9X^2 + 5X)/(6X^2 - 15X + 10) substituted (delta = 0), our polynomials satisfy n_j = X n_(j-1)
(j = 2..6), t(D) = X u(D) and sg(D) = 2u(D) identically in D, u(X) = u'(X) = 0 (u = const (D - X)^2), and the
numerator bb of beta vanishes identically. So M = 0 modulo delta in all slots (README step 5) [P from these].

## 6. Degree 72 for I-beta and II-alpha (deg72.jl, logs `logs/deg72_*.log`) [X]

Our own source equations (src_own.jl, check B of the B-B inputs): P (theta equation) and Q (row 1), cleared and made
primitive over Q[a, D]: deg_c P = 6, deg_c Q = 7, (deg_a, deg_D) = (13, 6) and (18, 9), so deg_c Res_D(P, Q) <= 96.
For each of the 97 scales c0 = 1..97 we computed R(a, c0) = Res_D(P, Q)(a, c0) exactly over Q[a] (the D-degrees
never drop): for both states deg_a R(a, c0) = 219 for every c0 and the gcd G of the 97 specializations has degree
147 (factors listed in the logs; for II-alpha they include (6a^2-15a+10)^18 and the degree-5 factor of the T = 0
locus noted in o14_bb_inputs_b). By interpolation in c, G divides R(a, c) and deg_a R <= 219, so the part of R not in
the fixed content has a-degree at most 72 [X + P]. This reproduces ChatGPT's numbers (219, 147, 72) from different
source equations and different code.

## Reproduction (workstation, Julia 1.10, Nemo 0.57, environment copied from check B of round 8)

Work folder with `code/`, `data/` (C.txt = our curve, SHA-256 46ae311d...; iib; centres.txt and bnd.txt from
json2txt.py / bnd2txt.py; cn.dat, ct.dat), `logs/`, `env/`. Single-threaded, `ulimit -v 33554432`.

    julia --project=env code/polycmp.jl data/iib
    PRUNEDEG=16 SCAP=200 SERIES=20,40,80 MAXDEG=16 julia --project=env code/branch10.jl twoX -2,1 4 421
    # all points: jobs/j2* (one line per run: log | environment | arguments), launched by code/seq.sh
    julia --project=env code/rescount.jl data/centres.txt data/cn.dat data/ct.dat
    julia --project=env code/rescount2.jl data/centres.txt
    julia --project=env code/points.jl data/centres.txt data/cn.dat data/ct.dat 2 data/points.txt
    SERIES=24,48 SCAP=150 julia --project=env code/modbranch.jl 1000003 data/points.txt
    julia --project=env code/points2.jl P 6 data/points_P.txt data/cn.dat data/ct.dat   # P = 1000037, 1000187, 1000231
    SERIES=24,48 SCAP=300 julia --project=env code/modbranch.jl P data/points_P.txt
    julia --project=env code/points3.jl data/bnd.txt data/points3.txt 2;  modbranch.jl 1000003 data/points3.txt
    julia --project=env code/points4.jl P 3 data/points4_P.txt;  modbranch.jl P data/points4_P.txt
    # j and q bases at 1000249, 1000313, 1000367: sh jobs/jq_points.sh writes data/pts_jq_P.txt; then modbranch.jl P
    # p35, p45 and oneX1 bases: sh jobs/p3545.sh writes data/pts_p3545_P.txt (seven primes); then modbranch.jl P
    # exact tree structure only (no series): jobs/t20, t21, t24, t25 (PRUNEDEG small, SERIES=0)
    julia --project=env code/pureid.jl
    julia --project=env code/deg72.jl Ib;  julia --project=env code/deg72.jl IIa
    python3 code/compare.py cgpt/order14-24/bb/round10/checks.log logs/branch

Costs: polycmp, pureid, deg72 under 2 minutes each; rescount about 5 minutes, rescount2 about 10 minutes; each exact
tree 1-6 minutes, exact series 1 s to several minutes per leaf (degree-6 fields with ramification 6 are the slowest);
modbranch about 1 s per point after a one-minute start. Peak memory below 4 GB per job.

## Open

- Exact (not modular) recomputation of the large families (ed, uc, ns, di, ti, dz, tz, charts, recurrences,
  4,883 ordinary poles); ChatGPT's own certificates are exact with Hensel lifting, ours only sample them [M].
- The orders of tau at the scale-zero places and the origin group remain quoted from rounds 7 and 8 [Q]; our samples
  agree at the sampled points [M].
