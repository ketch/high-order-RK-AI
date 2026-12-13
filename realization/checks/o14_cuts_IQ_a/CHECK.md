# Check A (arguments and reproduction): necessity of the cuts Q and I in case A2, order 14 with 24 stages

Date: 2026-12-13. Checker A; checker B works independently. Not peer reviewed.

**Object.** `cgpt/order14-24/round4.md`, line 13: "The 4-by-4 common-quartic cut Q and the degree-69 polynomial I are the
cuts of round three and the prefix-invariant proof. We use their necessity on the corresponding physical openings,
including the prefix rank condition"; the identity I Res(D,E)^3 J_4^15 = Res(F,B) (round4.md, line 47) and J_4 != 0.
Sources read: `round3.md` ("A four-by-four quartic test"), `interior/end_checks/README.md` (sections "One univariate
opposite-prefix test", "Removing the rank-three Hankel factor", "A cubic in the double node and the common-quartic
test"), `interior/README.md` (branch 3, opening equations), `interior/last_pair/README.md` (A2 sections), README
Sections 1, 6, 7, 10.3, and the scripts listed in Section 3. FINDINGS 215, 233 and 234 quote this necessity.

Labels: [P] proved by hand (here: checked line by line or reproved), [X] exact computation, [M] modulo a prime,
[R] ChatGPT's script rerun with identical output, [Q] quoted, not checked here.

## Verdict

| Item | Verdict |
|---|---|
| 1. Statement of the claim | Made precise in Section 1. The phrase "prefix rank condition" is not defined anywhere in `cgpt/order14-24/`; the only condition that fits is J_4 != 0 (correction C1). |
| 2a. Q = 0 at a common-quartic end | **Holds** [P]; the identity Res_{4,3}(F,L) = a_4^5 det M is correct [X, own code and rerun]. Uses only f_5 != 0 and the two vanishing conditions S(J^2 f) = S(J^2 q_*) = 0. |
| 2b. I = 0 at a genuine II-beta F2 end with J_4 != 0 | **Holds** [P], given the quoted one-end structure (Section 4). The decisive object is the multihomogeneous resultant R_129 of the three forms P_G(c), D - cE, U - cV, which vanishes at every such end with no nonvanishing condition; I = R_129 / J_4^15 up to a nonzero constant. |
| 2c. Identity I Res(D,E)^3 J_4^15 = Res(F,B) | **Holds** (up to a nonzero rational constant, which is the convention of the source) [P]. First division: ChatGPT's argument has a small gap (why the cofactor is a power of Res(D,E) only), closed in Section 2.3 [P]; checked on random lines with independent coefficients [X]. Second division: argument correct [P]; orders (1, 3, 24) confirmed at four points of J_4 = 0 [X]; on three random lines Res(D,E)^3 J_4^15 divides Res(F,B) exactly with quotient of degree 69 [X]. |
| 2d. J_4 != 0 and the divisions | J_4 != 0 at every regular end not on the common-quartic cubic: **holds** [P], given the quoted exclusions (stage-nine Hankel determinant != 0, H != 0, f not proportional to h, distinct nonzero nodes; scripts rerun [R]). q_* in V exactly on the stated (3,3) cubic [X, own]. **No physical case is lost** by any division (Section 2.5). |
| 3. Reproduction | All eight relevant scripts rerun on a copy: output identical to the archived logs except the renamed stored-tableau file names [R]. Own code for the Q identity [X], the I identity and orders [X], positive and negative controls [X], and end-to-end controls at genuine II-beta F2 ends modulo 10,007 [M]. |

**Overall: the necessity of Q = 0 and I = 0 as used in round 4 holds**, with the corrections and remarks below. It rests
on quoted inputs listed in Section 4 (one-end structure, opening classification, and the exclusions that give J_4 != 0),
not on anything computed only modulo a prime.

## 1. What is claimed (task 1)

Notation (new here). f = f_1 t + ... + f_5 t^5 is the quintic of the left end of a hypothetical A2 pair (README
Section 1: the polynomial of the line T_5(11)), g = g_1 t' + ... + g_5 t'^5 that of the right end in reflected time
t' = 1 - t, w the common node of the central stages 12, 13 (left time), B(p, q) = int_0^1 p(t) q(1-t) dt.
J = integration from 0. V = U_5(9), the two-dimensional plane of quintic polynomials of columns vanishing through
stage 9; U_7(11) similarly. In normalized opening units (c = 1) of ordinary II-beta: q_4 = t(t-1)(t-1/2)(t-k),
h = (t-x) q_4 in V; physical nodes c (stage 4), Y = ck (stage 6), X = cx (beta node, stage 9). G = c_10 = c_11 in
genuine F2. q_* = t(t-c)(t-Y)(t-X).

* **Physical openings.** In A2 with independent central columns (README 10.3), after the one-end exclusions
  (FINDINGS 234) each end is in ordinary II-beta, genuine flag F2, on the regular curve of bidegree (48,29) or the
  common-quartic cubic of bidegree (3,3) in (k, x) (on the cubic, q_* is in V and V = q_* P_1). Both ends satisfy
  f_1 f_5 != 0, w(1-w) != 0, and the opening guards (c != 0; 1, k, x distinct and nonzero after the excluded slices).
* **Moments.** For the left end S_j = B(t^j, (t'-(1-w)) g), j = 1..7 (round4.md, "In I_L use the seven moments");
  for the right end exchange f, g and w, 1-w. m_i = S_{i+3}/((i+2)(i+3)) = S(J^2 t^{i+1}), i = 0..4;
  a_i = f_{i+1}.
* **Q** = det M, M the 4x4 matrix of round3.md in (a, m), with the actual m_4 (not substituted). Claim: Q = 0 at a
  common-quartic end. Nonvanishing used: f_5 != 0.
* **I** = Res_{7,12}(F, B) / (Res_{3,3}(D, E)^3 J_4^15) with F, B, D, E, J_4 of end_checks/README.md (definitions
  in `code/own_prefix_invariant.py`); claim: I is a polynomial, homogeneous of degree 69 in S, and I = 0 at a regular
  end. Nonvanishing used: J_4 = det(S_{1+i+j})_{i,j<4} != 0 ("prefix rank condition", see C1).
* **Use in round 4.** At a physical pair all cuts of the assignment vanish at the same point (f, g, w) of the residual
  central curve: mixed assignment Q_L = I_R = 0, regular/regular I_L = I_R = 0; hence the same-point norms
  Psi_z^mix = H_f^69 H_g^4 Norm(Q~ + z I~_R), Psi_z^reg = H_f^69 H_g^69 Norm(I~_L + z I~_R) vanish at w_0 for every z,
  and w_0 is a root of their gcd (w^240, resp. w^833 (w-1)^833), contradicting w_0(1-w_0) != 0. The identity is also
  used to compute lower bounds for the order of I at the endpoint Puiseux sheets (subtracting 3 ord Res(D,E) +
  15 ord J_4 from ord Res(F,B) when these are exact, else using 0); this needs I to be a polynomial. ChatGPT's code
  (`interior/round4/same_point.py`) uses exactly these definitions: Q = det4(moment_matrix(f, weights(moments(g,
  1-w)))), I_R = invariant(moments(f, w)), I_L = invariant(moments(g, 1-w)), with gram(i,j) = i! j!/(i+j+1)! = B(t^i,
  t'^j), and it asserts S(J^2 f) = 0 at every sample.

## 2. Rederivation (task 2)

### 2.1 The functional S [P, given README Section 1 Q]

The right-end column for (t'-(1-w)) g vanishes at the central stages (node 1-w in reflected time) and on all reflected
stages before them, so it is supported on left stages <= 11. A left column with polynomial p in U_7(11) is supported
on stages >= 12. Total word length <= 7 + 6 = 13, so their pairing is B(p, (t'-(1-w)) g) and it is zero (disjoint
supports). Hence **S kills U_7(11)**. This is all that Q needs. For I one also uses that U_7(11) = Q_2(f) has
codimension one in V_7 = t P_6 (rank six, README Section 7), so S is a multiple (possibly zero) of the stage-eleven
normal; both cuts are homogeneous (degrees 4 and 69 in S), so the multiple does not matter.
Own exact check Q3: S(J^2 f) = sum a_i m_i = -(B(tJ^2 f, g) - w B(J^2 f, g)), two of the eight central forms, and
S(p) = -B((t-w) p, g) [X].

### 2.2 Q [P; identity X]

On the common-quartic cubic V = q_* P_1, so f = (t - z) q_* up to scale; z != 0 since f_1 != 0, and f_5 != 0 since
deg f = 5. With F(x) = f(x)/x and L(G) = sum_{j=1}^4 S(J^2 t^j) sum_{i=j+1}^5 f_i G^(i-j-1):
- L(G) = S(J^2 q_G) - (S_2/2) F(G) identically, q_G the synthetic quotient of f by t - G (own check Q2 [X]).
  At G = z: q_z = f/(t - z) is proportional to q_* in V, and J^2 V lies in U_7(11) (strict triangularity), so
  L(z) = 0. Also F(z) = 0.
- F has true degree 4 (a_4 = f_5 != 0), so the fixed-degree resultant Res_{4,3}(F, L) = a_4^3 prod L(roots of F) = 0,
  also when L drops degree or z is a repeated root.
- Res_{4,3}(F, L) = a_4^5 det M whenever S(J^2 f) = sum a_i m_i = 0 and a_4 != 0 [X: own check Q1, exact in
  Q(a)[m] after substituting m_4 = -(sum_{i<4} a_i m_i)/a_4; ChatGPT's universal check rerun]. S(J^2 f) = 0 holds by
  2.1 (or by two central forms, Q3).
So det M = 0. Only f_5 != 0 is divided by. The identification of z with the double node G (end_checks, three-point
test) is not needed (remark R2). Positive controls: random rational common-quartic f (including a double root) and
random S with S(J^2 f) = S(J^2 q) = 0 give det M = 0; dropping S(J^2 q) = 0 gives det M != 0 (Q4 [X]).

### 2.3 I [P]

**Common zero at a physical end.** Let H_j = S_{j+1} - G S_j, i.e. H(p) = S((t-G) p) on V_6. In genuine F2
(c_10 = c_11 = G), (t-G) U_6(9) lies in U_7(11), so H kills U_6(9) and is a multiple of the stage-nine row N
(R_6(9) is one-dimensional [Q, README Section 1]). In II-beta, N((t-X) t^j) = v F_j with F the stage-seven functional
F(p) = p(Y) - alpha p(c) on t P_4 [Q, interior/README.md beta rows; own check H2 that h is in V]. Hence H kills
t^i q_c, i = 1, 2, 3, with q_c = (t-c)(t-Y)(t-X): the coefficient vector of q_c lies in the kernel of the 3x4 Hankel
matrix (H_{1+i+j}). Its signed cofactors define P_G. Either that matrix has rank three, and P_G is proportional to q_c,
or rank below three and P_G = 0. In the first case h = t(t - c/2) P_G up to scale; S(J^2 h) = 0 (J^2 V in U_7(11))
gives D = cE, and H(Jh) = S((t-G) Jh) = 0 ((C-G) A x_h vanishes through 11) gives U = cV; and P_G(c) = 0. In both
cases **(G, c) is a common zero in P^1 x P^1 of the three bihomogeneous forms P_G(c), D - cE, U - cV** (bidegrees
(3,3), (3,1), (4,1) in (G, c); coefficient degrees 3, 4, 4 in S). No nonvanishing condition is used: not
J_4, not Res(D,E), not E(G) != 0, not the rank of the Hankel matrix.

**The resultant R_129.** Let R be the multihomogeneous resultant of three forms of these bidegrees with independent
coefficients (the reduced equation of the image of the incidence variety; it vanishes exactly when the forms have a
common zero in P^1 x P^1; it is irreducible, of degree 7, 15, 12 in the coefficients of the three forms, the mixed
intersection numbers of the other two [standard; e.g. Gelfand, Kapranov, Zelevinsky, *Discriminants, Resultants and
Multidimensional Determinants*, 1994, Ch. 3]). Substituting the S-dependent coefficients gives R_129(S), of degree
7*3 + 15*4 + 12*4 = 129, and **R_129(S) = 0 at every genuine II-beta F2 end** by the previous paragraph.

**First division: Res(F, B) = kappa R Res(D,E)^3, kappa != 0, with independent coefficients** (F = DV - EU,
B = sum_k P_k(G) D^k E^(3-k), P_k the coefficient of c^k). ChatGPT's argument (end_checks/README.md line 167) gives the two
vanishing loci and the exponent 3 by a degree count, but does not say why the cofactor has no other factor. Completed
argument [P]:
1. R divides Res(F, B): at a common zero with E(G0) != 0, c0 = D/E gives F(G0) = 0 and B(G0) = E^3 P(G0, c0) = 0; at
   c0 = infinity, E = V = P_3 = 0 at G0 gives F(G0) = B(G0) = 0 (G0 = infinity is handled by homogenizing G);
   R is irreducible.
2. Degrees: Res_{7,12}(F, B) has degree 7 in P, 12*1 + 7*3 = 33 in (D, E) and 12 in (U, V); R has 7, 15, 12. So the
   cofactor C = Res(F,B)/R depends only on (D, E) and has degree 18.
3. If D, E are coprime (including at G = infinity) and F, B have a common root G0, then the three forms have a common
   zero: E(G0) != 0 gives c0 = D(G0)/E(G0) with U - c0 V = 0 and P(G0, c0) = 0; E(G0) = 0 forces D(G0) != 0, hence
   V(G0) = 0 and P_3(G0) = 0, a common zero at c = infinity. For fixed coprime (D, E) there are (P, U, V) with
   R != 0 (take V = 0, U with four simple roots, P nonzero at the four points (G_i, D(G_i)/E(G_i))). So C(D, E) != 0
   whenever Res(D, E) != 0; Res(D, E) is irreducible of degree 6, so C = kappa Res(D,E)^3.
[X] own check L4: on three random lines of independent coefficients (all coefficients affine in tau), Res(D,E)^3
divides Res(F,B) and the quotient has degree exactly 34 = 7 + 15 + 12 in tau.
Specializing to S: Res(F,B)(S) = kappa R_129(S) Res(D,E)(S)^3, with Res(D,E)(S) not identically zero (L1).

**Second division: J_4^15 divides R_129(S)** (end_checks, two paragraphs from "For the second division"). Checked
line by line [P]: J_4 is irreducible (own check H1 [X]; degree 1 in S_7 with coefficient J_3, so the direction e_7
is transverse where J_3 != 0). At a generic point of J_4 = 0 (three distinct nonzero nodes r_i, nonzero weights),
the 3x4 matrix (H_{1+i+j}) at G = r_i has rank <= 2 (two atoms), so P_G, D, E, U, V vanish at (eps, G) = (0, r_i);
hence F vanishes there to order >= 2 and B to order >= 4. If F has a root of multiplicity exactly 2 at each r_i and
keeps degree 7 (open conditions, verified at ChatGPT's example), Weierstrass preparation gives the two nearby roots
valuation >= 1 (the Weierstrass quadratic lies in (eps, G - r_i)^2), so ord_eps Res(F, B) = sum ord B(roots) >= 3*2*4
= 24, and ord_{J_4} Res(F, B) >= 24. One example with ord_eps Res(D, E) = 3 gives ord_{J_4} Res(D, E) <= 3. So
ord_{J_4} R_129 >= 24 - 9 = 15, and I := R_129 / J_4^15 (up to the constant) is a polynomial of degree 69.
[X] own check L2: at ChatGPT's example (S_{j+1} = 1 + 2^j + 3^j, direction e_7) and at three random three-atom points
with random directions, the orders at tau = 0 of (J_4, Res(D,E), Res(F,B)) are exactly (1, 3, 24); so the order of
I there is 0. [X] own check L1: on three random rational lines S0 + tau S1, Res(F,B), Res(D,E), J_4 have degrees 201,
24, 4, Res(D,E)^3 J_4^15 divides Res(F,B) exactly, and the quotient has degree 69. (Exact on each line; the identity in
Q[S] itself rests on the [P] argument.)

**Conclusion for I.** At a genuine II-beta F2 end R_129(S) = 0; R_129 = kappa' I J_4^15 with kappa' != 0; so J_4 != 0
gives I(S) = 0. The division by Res(D,E)^3 is never used at a physical point. [X] own check L5: S chosen so that the
three forms have the common zero (G0, c) **and** D(G0) = E(G0) = 0, so Res(D,E) = Res(F,B) = 0: still I(S) = 0 (J_4 != 0),
computed on a line through S.

### 2.4 J_4 != 0 (the "prefix rank condition") [P, given quoted exclusions]

The argument of end_checks ("Put J_4 = ...") is correct: the rows of (H_{1+i+j}) are row_{i+1} - G row_i of the
4x4 Hankel matrix of S; they have rank three because H = kappa N with kappa != 0 (`evaluation_normal.py`, [R]) and the
stage-nine Hankel determinant is nonzero on all remaining shapes (`hankel_faces.py`, [R]; the boundary factors are
excluded by the A2 scale tests). If J_4 = 0 both matrices have the same one-dimensional kernel q_c; with c, Y, X
distinct and nonzero (opening guards and excluded slices [Q]) S is a sum of three evaluations with nonzero weights,
and S(f) = S(tf) = S(t^2 f) = 0 forces f(c) = f(Y) = f(X) = 0. So f and h are divisible by q_*. Either f is
proportional to h (excluded on the regular curve by `distinguished.py`: every admissible fibre fails both scale tests
[R, Q]) or V = q_* P_1, i.e. q_* in V. **Own exact check H2 [X]:** with the ordinary II-beta rows (normalized c = 1,
[u:v] = [p:-e]), F(q_*) = 0 identically and gcd(N(q_*), N(Jq_*)) = (k-1) x^2 k^3 times exactly the (3,3) cubic of
`interior/README.md`; so q_* in V only on the common-quartic cubic. The modular search of `own_opening_controls.py`
found q_* in V at exactly the roots of that cubic for k = 2..11 modulo 10,007 [M].

Thus: an end not on the cubic has J_4 != 0 and I applies; an end on the cubic (q_* in V) is a common-quartic end and Q
applies, whether or not it also lies on the regular curve. Every pairing of ends is therefore covered by one of the
three assignments of round 4 (cq/cq, cq/regular up to reflection, regular/regular). J_4 != 0 on the common-quartic
component (`three_atoms.py`) is not needed for round 4 (remark R3).

### 2.5 No physical case is lost by a division

- Q: only a_4 = f_5 is divided by; f_5 != 0 at every A2 end (README Section 6, last paragraph [Q]). Fixed-degree
  resultants handle a drop of deg L and repeated roots.
- I: Res(D,E)^3 is never divided by at a physical point (2.3); J_4 = 0 occurs only on the cubic (Q used there) or
  for f proportional to h (excluded); P_G = 0 (Hankel rank < 3), E(G) = 0 (c at infinity) and a common root at
  G = infinity are all covered by the projective resultant R_129.
- Scale of S: S = kappa * (stage-eleven normal), kappa possibly 0; both cuts are homogeneous, so Q = 0 and I = 0 hold
  for the B-moments whenever they hold for the normal (and trivially if kappa = 0). J_4 != 0 is a statement about the
  normal; it is needed only to conclude I(normal) = 0.
- The rank-three conditions (stage-nine Hankel, H != 0) are used only for J_4 != 0, not for R_129 = 0.

## 3. Reproduction (task 3)

**Reruns [R]** (`code/run_cgpt_scripts.sh`, on a copy on the workstation; Python 3.12.3, **SymPy 1.14.0**,
python-flint 0.9.0, NumPy 1.26.4, FLINT 3.6.0; one core; each script at most 1.6 s and 107 MB resident):
`end_checks/hankel_faces.py`, `evaluation_normal.py`, `one_variable_prefix.py`, `flag_cubic.py`, `distinguished.py`,
`three_atoms.py`, `prefix_invariant.py`, `last_pair/a2_round3.py`. All 63 output lines occur verbatim in
`interior/checks.log` or `round3.log`, except three lines of `flag_cubic.py` in which only the stored-tableau file
names differ (`s25_p14_realization_*.txt` now, `s25_p14_*.txt` in the log; residuals identical). The archived factor
files `distinguished.jsonl`, `prefix-invariant.jsonl`, `rank-three.jsonl` are reproduced identically.
Log: `logs/rerun_cgpt_scripts.log`; SHA-256 manifest of the copy: `logs/src_manifest.sha256`. The copy needs the
stored 25-stage tableaux from `search/solutions/` at the relative path `../../search/solutions`.

**Own code** (not importing ChatGPT's modules):

| Script | What | Result |
|---|---|---|
| `code/own_quartic_cut.py` (SymPy) | Q1-Q4 of 2.2 and Q3 of 2.1 | all pass [X] (`logs/own_quartic_cut.log`) |
| `code/own_prefix_invariant.py L1..L5` (python-flint, exact rationals; Sylvester determinants and Newton interpolation) | L1 random lines, L2 orders on J_4 = 0, L3 planted common zero (I = 0, J_4 != 0; changing S_3 gives I != 0), L4 generic first division, L5 planted common zero with Res(D,E) = 0 | all pass [X] (`logs/own_prefix_L*.log`) |
| `code/own_qstar_hankel.py` (SymPy) | H1 J_4 irreducible, linear in S_7; H2 h in V, q_* in V exactly on the (3,3) cubic | pass [X] (`logs/own_qstar_hankel.log`) |
| `code/own_opening_controls.py 10007 2,3,4,6,7,8` (own modular code) | end-to-end: build V from the II-beta rows, solve flag F2 and tail, S = normal of Q_2(f), G from (t-G)V in <f,tf,Jf> | 8 regular ends: P_G(c) = 0, D = cE, U = cV, Res(F,B) = 0, J_4 != 0, Res(D,E) != 0, so I = 0; 4 common-quartic ends: S(J^2 f) = 0 and Q = 0; changing S_3 gives Res(F,B) != 0, resp. Q != 0 [M] (`logs/own_opening_controls.log`). At the common-quartic ends Res(F,B) = 0 as well (remark R4). |

Run times: each own script finished within a few minutes on one core under an 8 GB virtual-memory cap.

## 4. Inputs quoted and not checked here [Q]

README Section 1 (pairing of columns and rows of total length <= 13, dimensions of T_k(s), one-dimensionality of
R_6(9), U_7(11) = Q_2(f)); README Sections 6-7 (A2 setup: f_1 f_5 != 0, w(1-w) != 0, rank six, genuine F2 with
c_10 = c_11 = G); the opening rows of ordinary II-beta (stage-seven and stage-nine recurrences, `interior/README.md`,
from `order14_proof/NOTES.md` "Levels"); the reduction of every A2 end to the regular curve or the common-quartic
cubic of ordinary II-beta F2 (checked twice, FINDINGS 234); the content of the exclusions behind J_4 != 0 (stage-nine
Hankel boundary, H != 0, f proportional to h, slices x = k, 1, 0): rerun here with identical output, not rederived;
standard facts on multihomogeneous resultants.

## 5. Corrections and remarks

- **C1 (wording).** round4.md line 13, "including the prefix rank condition": the term is not defined in
  `cgpt/order14-24/`. Replace by: "using J_4 = det(S_{1+i+j})_{0<=i,j<=3} != 0 at every regular end
  (end_checks/README.md, 'Removing the rank-three Hankel factor'); Q needs only f_5 != 0".
- **C2 (gap closed).** end_checks/README.md, first division: add the argument of 2.3, item 3 (for coprime D, E a
  common root of F, B gives a common zero of the three forms), which shows that the cofactor of R is a power of
  Res(D,E) only. The identity holds up to a nonzero rational constant (round4.md writes it as an equality, which is
  the definition of I).
- **R1.** The necessity of I does not use Res(D,E) != 0, the rank of the H-Hankel matrix or E(G) != 0; only J_4 != 0.
- **R2.** For Q, any root z of f/t with f/(t-z) in V suffices; the identification z = G is not needed.
- **R3.** `three_atoms.py` (J_4 != 0 on the common-quartic component) is not needed for round 4, since Q is used there.
- **R4.** I = 0 holds at every genuine ordinary II-beta F2 end with J_4 != 0, common-quartic ones included (controls).
- **Typo.** round3.md, definition of d: ",qquad" lacks the backslash.

## 6. Statement that holds

Let a hypothetical 24-stage method of order 14 (linear problems) be in case A2 with independent central columns, and
let f, g, w and S be as in Section 1. Given the inputs of Section 4:
(a) [P, X] if the left end is on the common-quartic component (q_* in U_5(9)), then Q_L = det M(f, S) = 0;
(b) [P] if the left end is in ordinary II-beta with genuine flag F2, then R_129(S) = 0, and I(S) = 0 if
J_4(stage-eleven normal) != 0, which holds at every such end off the common-quartic cubic;
(c) the same at the right end after exchanging f, g and w, 1 - w;
(d) every A2 end is covered by (a) or (b), so the three assignments of round 4 exhaust all A2 pairs;
(e) [P; X on random lines and at points] I = Res(F,B)/(Res(D,E)^3 J_4^15) is a polynomial of degree 69 in S
(up to a nonzero rational constant), so the valuation bounds of round 4 that use this identity are valid.

## 7. Files and reproduction

- `code/run_cgpt_scripts.sh`: reruns ChatGPT's scripts on a copy (place the copy at `repo/cgpt/order14-24` and the
  stored tableaux at `repo/search/solutions` next to `code/`; needs FLINT and a Python with SymPy 1.14 and
  python-flint; SymPy 1.12 breaks some of ChatGPT's scripts). Run pinned to one core, e.g.
  `taskset -c N bash code/run_cgpt_scripts.sh > rerun.log`.
- `code/own_quartic_cut.py`, `code/own_prefix_invariant.py [L1 L2 L3 L4 L5]`, `code/own_qstar_hankel.py`,
  `code/own_opening_controls.py [prime] [k list]`: own checks; run with the same Python.
- `logs/`: all outputs; `logs/src_manifest.sha256`: hashes of the checked copy of `cgpt/order14-24`.
