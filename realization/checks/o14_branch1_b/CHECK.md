# Check B of the exact exclusion of branch 1 (order 14, 24 stages, linear problems)

Date: 2026-12-11. Independent checker B (AI agent); not peer reviewed. Checker A (the Groebner basis and
membership chain) worked separately; I did not see their work.
Object checked: `realization/one_more/order14_24_branches/NOTES.md`, branch 1, in particular the dated section
"Branch 1: exact chain completed (2026-12-11)", Results items 1-6, and the README of ChatGPT
(`cgpt/order14-24/README.md`, Secs. 6 and 8) on which it rests. Author's inputs used: `b1/b1_polys.txt`
(MD5 7e261633...), `b1/b1_e.txt` (MD5 893f05c8..., identical to the workstation copy used in the chain),
`R1_Q.txt` (workstation, MD5 6b94e817...). Nothing in the author's folders was modified.

Labels: [P] proved here by hand; [X] my own exact computation (or full column rank modulo a prime, which
implies full rank over the field of characteristic 0 via the stated lifting argument); [M] my own computation
modulo a prime only; [Q] quoted, with location; [R] the author's statement, reproduced.

## 1. Verdict

**Holds (for the part assigned to check B), with minor corrections to the note's text.**

The mathematical chain around the computation is correct:

* (a) The ideal I = <W, D, E, D_Y(X), Delta> (and I' = <W, D, E, R1>) is satisfied by every admissible point of
  the remaining branch-1 component, using only necessary conditions; I rebuilt all five generators from the
  README formulas with my own code, and they agree with the author's file up to sign [X]. The only hypotheses
  used are "b outside the finite shape list" and "F(c) != 0"; both complements are covered by other parts of
  README Sec. 8 [Q] (not checked here, see Sec. 6 below). I' is a necessary relaxation, not an exact
  description: that is all the exclusion needs.
* (b) m = c Y (Y-c) lc_Y(D) is nonzero at every admissible point of that component: c, Y, Y-c by opening II [Q];
  lc_Y(D) by a short proof [P] with an exact content computation [X] (Sec. 3). So e^2 m^6 in I' gives e(b) = 0
  there.
* (c) R1 = Res_X(D_Y(X), Delta) lies in <D_Y(X), Delta> over Q: explicit cofactors u, v with
  u D_Y(X) + v Delta = det(Sylvester) = +-R1_Q.txt, checked exactly [X].
* (d) Every root of e is excluded [X], with my own implementation of the eight opening tests of README Sec. 6,
  at places different from the author's (primes 5003 and 5011 instead of 1009-1031 and 3001-3023), and with
  my own proof that each factor of e gives one Galois orbit. The README Sec. 6 lifting argument is correct;
  I give a slightly simpler form of it (Sec. 4).
* (e) Modulo two new primes, 400000009 and 300000007, with my own polynomials and scripts:
  e^2 m^6 lies in I', while e m^6 and e^2 m^5 do not [M]; see Sec. 5 for the other numbers.
* (f) What remains open for order 14 with 24 stages: Sec. 6.

Corrections (none affects the conclusion):
1. The note is internally inconsistent: the Summary (lines 11-25), "Status of branch 1" and the update
   paragraphs (lines 25 and 382) still say that completeness is only [M], while the dated section of
   2026-12-11 says [X]. The Summary should be updated (conditional on check A).
2. Dependency list, item 5 of the dated section: "the nonvanishing of c, Y, Y-c and lc_Y(D) at admissible
   points (README Sec. 8, opening II; not rechecked here)". The source for c, Y, Y-c != 0 is opening II
   (`realization/one_more/order14_proof/NOTES.md`, Lemma 2: c = c_4 = c_5 != 0, c_6 not 0 or c_4; README Sec. 3, 6).
   lc_Y(D) != 0 is not part of the opening; it follows from the F2 inclusion and the rank-two condition
   (README Sec. 8, "The result D(t) is cubic at an admissible point"), and that rank condition holds only
   outside the finite shape list (Sec. 3 below). The note should say so, since it makes branch 1 depend on the
   finite-shape orbit exclusions of README Sec. 8 (43 orbits) as well.
3. Not an error, but worth stating in the note: the two rational roots b = 5 and b = 6 of e are also roots of
   Res_t(F/t, JF/t^2), i.e. shapes where F and JF have a common nonzero root. Those b are in the README's finite
   shape list (`f2_shapes.beta_I`, "base"), so they are excluded twice (item 5 and the 43 orbits).
   At b = 5, 6, I also has points with Y = X = 1 (opening nodes equal to the central node; Sec. 5).

## 2. (a) The branch-1 system, re-derived

Setting (README Sec. 8, my reading): A1 with central nodes 0, k (k != 0, 1), the endpoint end (the end with
the central node 0) of valuation m = 1, in genuine F2 with opening state II-beta, its quintic F in units of k,
its opening nodes c, Y, X in the same units. The other cases of branch 1 (central pair {0,1}, valuation two,
F4, the other F2 states, the finite shape list, the quartic component F(c) = 0) are handled by other parts of
README Sec. 8 [Q]. Program: `mk_system.py` (sympy only, no ChatGPT or author code), log `logs/mk_system.log`.

| step | statement | label | how |
|---|---|---|---|
| 1 | F_1 = 1, F_{i+1} = (i-5)(i+8-b)/((i+1)i) F_i satisfies t(t-1)F = (-2+bt)JF + 7(6-b)J^2F | X | identity is zero; F_5 = (b-9)(b-10)(b-11)(b-12)/120 |
| 2 | (t-G)h in S_F = <F, tF, JF>, h = (t-X) t (t-c)(t-c/2)(t-Y) | Q | README Sec. 6 (F2: (t-G)h in S_v for the distinguished h of II-beta), Sec. 7 (inclusion for every member of V), Sec. 8 |
| 3 | F, tF, JF independent when F_5 != 0 | P | F_5 != 0 forces all F_i != 0, F not a monomial; compare t^1 then t^2 coefficients |
| 4 | the 2x3 matrix [row(c); row(c/2)], row(t) = (F, tF, JF)(t), has rank 2 unless F(c) = F(c/2) = 0, or F and JF have a common root c or c/2 | P | its minors are -(c/2)F(c)F(c/2), F(c)JF(c/2) - F(c/2)JF(c), cF(c)JF(c/2) - (c/2)F(c/2)JF(c); c != 0 |
| 5 | the exceptions in 4 force b to be a root of Res_t(F/t, F(2t)/t) or Res_t(F/t, JF/t^2) | X | both nonzero; factors: (b-4)(73b^5-...) and (b-5)^2(b-6)^3, up to factors of F_5 |
| 6 | these b are in the README's finite shape list | Q | `endpoint_opening.shapes` mode 'ratio' (Res(H, H(2t)), H = F/t) and `f2_shapes.beta_I` (`base` = Res(F/t, JF/t^2)); both are in `endpoint_places.check` for m = 1 |
| 7 | at rank 2: coefficient vector of (t-G)h is mu x (cross product), mu != 0; row.cross = (t-G)h/mu | P | (t-G)h vanishes at c, c/2; the kernel of the rank-two matrix is the line of the cross product; (t-G)h != 0 |
| 8 | d(t) = row.cross / (t(t-c)(t-c/2)) = (rational constant) c^3 (b-9) D(t) | X | content of d in Z[c,b] is c^3 (b-9) |
| 9 | D has roots Y, X, G and lc_t(D) != 0 at an admissible point | P | lc_t(d) = 1/mu != 0 by 7 (t^6 coefficient of (t-G)h is 1); hence lc_t(D) != 0 by 8 |
| 10 | E(Y) = [c^5 F(Y) - Y^3(6Y^2-15Yc+10c^2) F(c)] / (Y c (Y-c)), content 1 in Z[c,b], degree 3 in Y | X, Q | stage-seven functional of opening II kills F (README Sec. 3, 6; opening II in `order14_proof/NOTES.md` Lemma 2); divisor nonzero by opening II |
| 11 | Res_Y(D, E) = 4608 Q4^3 W, Q4 proportional to F(c)/c, W of bidegree (21,21), irreducible | X | sympy factorization; no pure-b factor |
| 12 | W = 0 at admissible points with F(c) != 0 | P | D, E have the common root Y; F(c) = 0 is the quartic component, excluded separately (README Sec. 8, "The quartic component is excluded") [Q] |
| 13 | D_Y(X) = 0 | P | D = lambda (t-Y)(t-X)(t-G); at X = Y the divided difference is D'(Y) = 0 |
| 14 | the allowed stage-nine functionals: N9((t-X)u) = lambda F7(u) on V_5 [Q, README Sec. 3 beta] form a 2-dimensional space (N9(t), lambda), spanned by A and H | P, X | A <-> (1, 0), H <-> (c^5 - Y^3(6Y^2-15Yc+10c^2), c^5); independent since c != 0; mk_system.py checks A((t-X)u) = 0 and H((t-X)u) = c^5 u(Y) - Y^3(6Y^2-15Yc+10c^2) u(c) symbolically |
| 15 | Delta = A(F)H(v) - A(v)H(F) = 0, v = J^2 q | P | N9 != 0 kills F and J^2 q (README Sec. 6 and Sec. 3 beta) [Q]; N9 = alpha A + beta H with (alpha, beta) != 0 |
| 16 | my W, D, E, D_Y(X), Delta equal the author's (b1_polys.txt) up to sign; my lc_Y(D) equals `lcD.txt` | X | exact polynomial comparison |

So every admissible point of this component is a zero of I, and its projection a zero of I' (with R1 in
<D_Y(X), Delta>, Sec. 3 (c)). No extra hypothesis enters beyond "b not in the finite shape list" (used in step
4 only) and "F(c) != 0" (step 12). Encoding control [M] (`ctl_encoding.py`, log `logs/ctl_encoding.log`): at 15
F_p-points of I with m != 0 (p = 10007, 10009; b over all roots of e mod p), the endpoint end's II-beta F2
generators of my opening-test code (the three F2 minors and the stage-seven equation) vanish, so the system
and the opening tests encode the same conditions; at these points the four rank-two minors vanish as well.

## 3. (b), (c): m != 0, and R1 in <D_Y(X), Delta>

(b) [Q, P, X]. At an admissible point of the component: c != 0, Y != 0, Y != c (opening II: c = c'_4 = c'_5 is
the nonzero opening node, c'_6 not 0 or c'_4; `realization/one_more/order14_proof/NOTES.md`, Lemma 2, and README
Sec. 3, 6, 8). lc_Y(D) != 0 by steps 7-9 above. Hence m = c Y (Y-c) lc_Y(D) != 0, and e(b)^2 m^6 in I' gives
e(b) = 0 at every admissible point of the component.

(c) [X] `r1_cert.sing` (generated by `mk_sing.py`; log `logs/r1_cert.log`, 31 s): with S the 6x6 Sylvester
matrix of D_Y(X) (degree 2 in X) and Delta (degree 4 in X), Singular computes the cofactors C_i of the last
column and u = C_1 X^3 + C_2 X^2 + C_3 X + C_4, v = C_5 X + C_6. Checked over Q: the rows of S are the
coefficient vectors of X^3 D_Y, ..., D_Y, X Delta, Delta; u D_Y(X) + v Delta = det S (14631 terms, free of X);
Singular's `resultant` equals det S up to sign; the author's `R1_Q.txt` equals det S up to sign. So
R1 in <D_Y(X), Delta> in Q[X,Y,c,b], with explicit cofactors.

## 4. (d) Every root of e is excluded

Program `orbits_b.py` (own code, python-flint and sympy; it does not import ChatGPT's or the author's
programs), log `logs/orbits_b.log`.

1. [X] e (degree 97) = (b-5)(b-6) e_3 e_10 e_12 e_22 e_48 over Q, content 1, all irreducible, multiplicity one
   (FLINT). No factor shares a root with F_5. [R] item 3.
2. [X] P_1(b,k): my own 5x5 middle-moment determinant (rows (a,d) = (0,1),(1,1),(0,2),(1,2),(0,3), entries
   B(t^a J^d f, t^j)) factors as constant x k^6 (b-10)(b-9)^2 x P_1 (`logs/detfactors.log`), with P_1 of degree 10 in b and k
   and leading coefficient 37102665600 in k; equal to the author's P_1 up to sign. Necessity: the six middle
   rows have the nonzero partner g in their kernel (README Secs. 7, 8) [Q], and k != 0, F_5 != 0.
3. [X] One Galois orbit per factor (instead of the author's irreducibility of Res_b(a, P_1)): for each factor
   a of degree > 1, a prime p with a simple root B of a mod p (p not dividing lc(a) or lc_k P_1) at which
   P_1(B,k) is irreducible of degree 10: p = 107, 313, 211, 191, 139 for degrees 3, 10, 12, 22, 48. By Hensel
   and Gauss's lemma over Z_p, P_1(beta,k) is then irreducible over Q(beta), so the pairs (beta,kappa) form
   one Galois orbit of degree 10 deg a. For b = 5, 6, P_1(b,k) is irreducible of degree 10 over Q. So
   seven orbits, degrees 10, 10, 30, 100, 120, 220, 480 (k = 0, 1 do not occur). [R] item 4.
4. [X] Places: p = 5003 or 5011, a simple root B of a mod p, a simple root K != 0, 1 of P_1(B,k) mod p.
   Hensel lifting gives beta~, kappa~ in Z_p with a(beta~) = 0 = P_1(beta~, kappa~), a member of the orbit.
   At every place the six middle rows have rank 4 mod p; the partner g0 is their kernel.
5. [X] At the opposite end (quintic g0, F2 row B(J^2 h, J F_phys), F_phys the physical endpoint quintic), all
   eight tests I/II x alpha/beta x F2/F4 give a Macaulay matrix of full column rank mod p, at every orbit
   (multidegrees (6), (6,3), (7,4,3), (6,3,4) as in the log). Planted-zero control [M] for each of the 56
   tests: after shifting every generator by its value at a random point (a common zero is planted), the same
   multidegree no longer gives full rank.
6. Comparison with the author (endpoint end, not needed for the exclusion): the endpoint end fails all eight
   tests at b = 5 and at the orbits of degrees 12, 22, 48; not all at b = 6 (I-beta, II-beta not excluded),
   degree 3 (II-alpha, II-beta) and degree 10 (II-beta). The author reports the same split (all eight at four
   orbits, some II-beta and alpha/I-beta tests open at three) [R].

Lifting argument (README Sec. 6), re-derived [P]: all data (F_i(beta~), kappa~, the pairing constants
i!j!/(i+j+1)!, the integrals J, the factor 1/2 in q) lie in Z_p for p > 15. Rank 4 of the middle rows mod p
gives rank >= 4 over Q_p; rank 5 would leave no partner (excluded outright); at rank 4 the signed 4x4 minors
of four rows with a unit minor give a kernel vector over Z_p whose reduction spans the kernel mod p, so g0 is
a unit multiple of the reduction of the true partner, and the tests are homogeneous in g. The projection pi
uses a pivot minor of [g, tg, Jg] that is a unit. Each generator is homogenized to its prescribed
multidegree ((2,1,1) for the coefficients of h, (2,1,0) for those of q, sums for minors, (5,3,0) for the
stage-seven equation), so its homogenization over Z_p reduces to the one used mod p (a generator that reduces
to zero only removes rows). A Macaulay matrix of full column rank mod p has a maximal minor that is a p-adic
unit, so it has full column rank over Q(beta~, kappa~): every monomial of that multidegree lies in the ideal,
and there is no zero in (P^1)^r over any extension, in particular no affine zero. Since each orbit is one
Galois orbit, one member suffices. [Q] The eight tests are necessary conditions at an A end (README Sec. 6,
"There are just two additional tests"; Sec. 8 for the F2 row with J F_phys).

## 5. (e) The modular picture, reproduced

Scripts `modp_400000009.sing`, `modp_300000007.sing` (generated by `mk_sing.py` from my polynomials, all
coefficients reduced modulo p in Python; Singular 4.4 allows p < 2^29), logs `logs/modp_*.log`. R1 is
recomputed modulo p by Singular's `resultant`; m = c Y (Y-c) lc_Y(D).

| quantity | p = 400000009 | p = 300000007 | author (p = 536870909, NOTES dated section items 3-4) |
|---|---|---|---|
| R1 terms | 14631 | 14631 | 14631 (over Q) |
| standard basis of I' (dp): elements, dim, vdim | 96, 0, 510 | 96, 0, 510 | vdim 510 (also over Q) |
| e^2 m^6 in I' | yes | yes | yes |
| e m^6 in I' | no | no | no |
| e^2 m^5 in I' | no | no | no |
| e m^5 in I' | no | no | - |
| degree of I' cap F_p[b] | 228 | 228 | 228 |
| saturation exponent of I' by m; vdim(I' : m^inf) | 6; 208 | 6; 208 | 6; 208 |
| b-eliminant g of I' : m^inf: degree; squarefree part | 135; 97 | 135; 97 | 135; 97 |
| sqfree(g) equal to e mod p (both divisibilities) | yes | yes | yes |

Times 1101 s and 970 s on one core. So the modular picture is reproduced at two new primes with my own
polynomials and scripts: the exponents (2, 6) in e^2 m^6 are the least ones of this shape, and modulo these
primes every root of e occurs (the converse direction, not needed for the exclusion).

## 6. (f) What excluding branch 1 changes, and what remains open

Order 14 with 24 stages (FINDINGS 60, 74; FUTURE_TASKS, High): excluding every 24-stage tableau of linear
order 14 would raise the lower bound to 25 and settle order 14. ChatGPT's case split (README Secs. 1-10):
A-B (mixed) and four same-type branches.

| case | status (as far as I can see) |
|---|---|
| A-B | excluded, README Secs. 2-4; checked (`realization/checks/order14_24_a/CHECK.md`, Secs. 1-5 correct) |
| Branch 1, A1 with an endpoint | central pair {0,1}, valuation two, F4, other F2 states, 43 finite-shape orbits, quartic component: README Sec. 8 [P, X], **not independently checked** (the check of Secs. 1-5 stops at Sec. 5). Remaining component (this check): excluded, conditional on check A (the membership e^2 m^6 in I' over Q) |
| Branch 2, A1 with neither endpoint | README Sec. 10.2 [P, X], not independently checked |
| Branch 3, A2 | common-quartic/common-quartic: README unit certificate [P, X], not independently checked. Mixed common-quartic/regular and regular/regular: **open** (`realization/one_more/order14_24_finish/NOTES.md`: [M] at two primes, exact order of vanishing at w = 0, 1 missing) |
| Branch 4, B-B | all seven state pairs finite, **open** (README Secs. 9, 10.4) |

So, if check A confirms the membership, branch 1 drops out of the open list (its last open piece was the
completeness of the degree-97 eliminant), and the order-14 question still depends on A2 (two assignments) and
B-B (seven pairs), plus independent checks of README Secs. 6-10, including the branch-1 pieces listed above.

## 7. Files and reproduction

* `mk_system.py` (a, b): rebuilds W, D, E, D_Y(X), Delta and compares with the author's file; writes
  `my_polys.txt` (workstation). `python mk_system.py b1_polys.txt my_polys.txt lcD.txt`, about 1 min.
* `mk_sing.py`: writes `r1_cert.sing` (c) and `modp_P.sing` (e). `python mk_sing.py my_polys.txt b1_e.txt P ...`;
  `r1_cert.sing` also reads the author's `R1_Q.txt`.
* `orbits_b.py` (d): `python orbits_b.py b1_e.txt 5003` (needs `b1_polys.txt` in the working directory for
  the P_1 comparison), about 5 min.
* `ctl_encoding.py`: encoding control, `python ctl_encoding.py my_polys.txt b1_e.txt`.
* `logs/`: all logs (`r1_cert_try1.log`, `r1_cert_try2.log`: first runs that stopped at a Singular syntax error
  in the cofactor part; their other lines agree with the final run).
Workstation: python 3.12 with python-flint 0.9.0 and sympy 1.14 (the venv of `~/rk_o14branches`, used read-only),
Singular 4.4.1; folder `~/rk_chk_o14b1_b/`; cores 15-17, one process per core, memory cap 32 GB per job.
Peak memory (resident): `mk_system.py` 82 MB, `orbits_b.py` 143 MB (reruns under `/usr/bin/time -v`,
`logs/mk_system_rerun.log`, `logs/orbits_b_rerun.log`; the reruns reproduce the first runs line by line apart
from the random planted points); Singular jobs about 40 MB when observed. The reruns took 6 s and 124 s.
