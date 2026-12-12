# Notes: check B of round 6 (order 14, 24 stages, five B-B pairs)

Summary of verdicts: `CHECK.md`. This file: method, results with labels, reproduction.

Notation: a = opening parameter (X for I-beta, k for II-alpha), D = normalized double node, c = scale,
T = normalized simple node, z = 1 - cT, y = 1 - cD; P(c), Q(c) the scale polynomials (degrees 6 and 7),
P(0), Q(0) their constant coefficients; C(a,D) the source curve (bidegree (90,54)); tau the reflected trace
determinant det(bI - xL); H(a), U(a,D) the round-5 identity tau*U = H*C_D; R_d the degree-d irreducible factor
of Res_D(P(0),Q(0)); F the remaining factor of H; p = 1,000,033.

## Task 1: header factorizations [X]

- `code/p0q0_sympy.py STATE` (laptop, SymPy, 8 s): solves the rows j = 4,5,6 of the local recurrence
  (our round-5 derivation) for T, s, beta, rows 3, 2 for n_1, n_0, forms P(0) = -n_0 and
  Q(0) = (D(s-2) - 2T) n_0 - (2(s-3)+beta) n_1, and factors Res_D of their numerators.
  Logs `logs/p0q0_{Ib,IIa}.log`. Factor degrees (multiplicities): I-beta 1(2),1(2),1(2),1(3),1(27),1(54),
  2(2),2(3),2(18),4,4(6),5(2),**12**,**30**; II-alpha the same pattern with **9**, **12** and 1(56), 2(27).
  So R_30, R_12 (I-beta) and R_9, R_12 (II-alpha) are unique of their degree; they equal ChatGPT's `.small`
  rows coefficient for coefficient (`data/candidates_*.txt`, written by our script).
- `code/hfactor.c` (FLINT): the header line (SHA-256 294a49f7... / 60ca42e5..., equal to the first line of
  each identity file, see task 3) is divided exactly by our candidate factors: I-beta (a-1)^2 R_12 R_30^2,
  II-alpha (a-1)^4 (6a^2-15a+10)^3 R_9^2 R_12; quotients F of degree 2335 / 2301 (content 2 / 4), squarefree,
  coprime to every candidate. Degree patterns of F modulo 30 primes above 2*10^6 (laptop) and 30 above
  3*10^6 (workstation): the intersection of subset sums is {0, deg F} [X: irreducible over Q].
  FLINT `fmpz_poly_factor` of the full H: I-beta content 2, factors (deg 1, mult 2), (12, 1), (30, 2),
  (2335, 1); II-alpha content 4, factors (1, 4), (2, 3), (9, 2), (12, 1), (2301, 1); the small factors printed
  equal ours. Logs `logs/hfactor_*_laptop.log`, `logs/ws/hfactor_*_full.log` (a few minutes each).
- Modulo p: F(717269) = 0 with F' != 0 (I-beta), F(180004) = 0 with F' != 0 (II-alpha), and no small factor
  vanishes there; the roots of F in F_p are {717269, 197150, 432582} and {180004, 881605}, as in ChatGPT's
  log [M].

## Task 2: the residue fibres [M]

`code/task2_fibre.jl STATE p a0 TABLE IDMOD P0Q0` (Julia 1.10, Nemo 0.57.2), with `code/src6.jl`, `code/core.jl`,
`code/iibtest.jl`. Logs `logs/ws/task2_{Ib,IIa}.log` (about a minute each).

In the algebra A = F_p[D]/C(a0,D) (C from the round-5 table): our source solve (all denominators units),
P(c), Q(c) with unit leading coefficient, Euclid in A[c] with unit leading coefficients and an exact final
division (so the scale gcd is linear at all 54 nodes), f from the six-moment inverse, the local identity
(D_y+1)(D_z f + s f) = beta f, the opposite plane on the pivot columns (5,6), membership of S g, tau in A.
Results:

| | I-beta, a0 = 717269 | II-alpha, a0 = 180004 |
|---|---|---|
| deg C(a0,.), squarefree | 54, yes | 54, yes |
| P degree 6 at every node; P(0) unit; scale gcd linear | yes | yes |
| local identity, membership | hold | hold |
| deg gcd(C, tau) | 1 | 1 |
| the trace zero D, its scale c | 923649, 499181 | 48245, 388280 |
| H(a0); deg gcd(C, U(a0,.)); identity in A | 0; 53; holds | 0; 53; holds |
| node where U(a0,.) != 0 | D = 923649 | D = 48245 |
| tr(S) at the point; eigenvalues distinct | 969144 != 0; yes | 887785 != 0; yes |
| assignment simple node w = tr(LS)/tr(S): twelve joint moments / opposite scalar rows | pass / pass | pass / pass |
| other assignment | pass / fail | pass / fail |
| both assignments: I-beta, II-alpha, II-beta opening (own tests); r, q | fail, fail, fail; deg r = 3, X^3 coefficient nonzero, gcd(r,q) = 1 | same |

Controls (same log): the table's inverse pairing equals ours; on three random fibres per source our c, T and
moments equal the table's, and tau*U = H*C_D holds in A (so our tau is the tau of the identity); planted
openings are found (5/5 for each of the three opening tests) and random moment vectors are rejected by the
I-beta and II-alpha tests (5/5).

Our I-beta / II-alpha opening test: the opposite moments m_2..m_6 = B(Jg, t^j) must be proportional to
c^j n_j(a) for the five high moments n_j of the state [Q: bb/backward.py `high`], with c != 0. With
m_2 m_3 != 0 and gcd(n_2, n_3) = 1 the solutions are the roots of gcd(G_4, G_5, G_6),
G_j = m_2 (m_3 n_2)^(j-2) n_j - m_j n_2 (m_2 n_3)^(j-2), off n_2 n_3; this gcd had degree 0 in all four cases.

Zero-scale factors (same log, end): places (p, a) = (2027, 1642) for I-beta R_12, (2003, 69) for R_30,
(2003, 1546) for II-alpha R_9, (2003, 1494) for R_12: G = gcd_D(P(0),Q(0)) linear; node multiplicity in C
2, 1, 1, 2; common scale at the node c^2, c, c, c^2; the remaining 52/53/53/52 nodes squarefree and coprime
to G, local identity and membership hold there, and tau has no zero there.

## Task 3: degrees [X]

- `code/degree_table.py` (log `logs/degree_table.log`): all numbers of the README table and of degrees.md
  reproduced (see CHECK.md).
- `code/ureduce.c` reading each identity file (`logs/ws/{Ib,IIa}_ureduce.log`): 55 lines; I-beta: H has 2410
  entries, deg H = 2409; 54 U rows of 2502 entries, largest a-degree with a nonzero coefficient 2501, row 53
  nonzero; max 7,611 bits. II-alpha: 2342 entries, deg H = 2341; rows of 2434 entries, largest a-degree 2433;
  max 8,015 bits. SHA-256 of the decompressed identities 4720eaeb... and 258b52c5..., as in the run notes, and
  equal to the uncompressed copies read by the verifier (`logs/ws/*_identity_sha256.txt`); first lines equal
  the round-6 headers (`logs/ws/*_firstline_sha256.txt`).

## Task 4: fibre counts

`code/counts.py VERIFYDIR` (log `logs/ws/counts.log`), run after the queue ended. It checks every range file
(summary consistent with the file name, good + skipped = range length, zeros = 54 x good, a final "seconds"
line), disjointness and contiguity of the ranges, and that each skipped fraction lies at its index in our own
re-enumeration of the fibre order of `round5/exact.cpp` (reduced fractions m/v, -m/v, v/m, -v/m, no repeats).
I-beta 3,876 and II-alpha 3,806 accepted fibres (see CHECK.md). This counts outputs; that each accepted fibre
satisfies the identity rests on the verifier aborting on a nonzero residual (it throws, the queue then writes
`FAIL` and keeps the `.part` file; neither is present).

## Reproduction

Laptop: `python3 code/degree_table.py`; `python3 code/p0q0_sympy.py Ib` (and `IIa`; writes `data/`);
`cc -O2 -o hfactor code/hfactor.c -lflint -lgmp`; `./hfactor HEADER data/candidates_Ib.txt 30 2000000 1000033 717269`.
Workstation (own folder, single-threaded, memory-capped): `code/run_reduce.sh STATE` (needs `ureduce`, writes
`data/STATE_idmod_1000033.txt`); `hfactor ... 30 3000000 ... full`; `julia --project=ENV code/task2_fibre.jl Ib
1000033 717269 TABLE data/Ib_idmod_1000033.txt data/P0Q0_Ib.txt 3` (ENV with Nemo 0.57); `python3 code/counts.py
VERIFYDIR`. Memory caps 4-8 GB per job; none was reached (peak memory not recorded).

## Open

See "Not checked" in CHECK.md.
