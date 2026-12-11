# Check of `../../real_certificates/NOTES.md` (real-field certificates), checker A (line by line)

2026-12-11. One agent, independent of the author. Not peer reviewed, not formalized.
Labels: [P] proof read line by line and rederived by hand; [X] exact computation (rational arithmetic);
[N] numerical; [Q] quoted, not checked here.

Workstation folder: `~/rk_chk_real_a` (core 22, one process at a time, 8 GB cap; total run time a few minutes).
My programs, written without using the author's code: `cor4_own.py`, `count_patterns.py`, `sos_own.py`,
`run_all.sh`; logs `logs/`.

## Verdict: holds with corrections

Lemma R, Corollaries 1 to 5, the two numerical consequences, the counting claim and the six SOS identities are
correct in substance. The corrections are to statements that are imprecise or slightly too strong. None of them
changes a conclusion of the note.

| item | verdict |
|---|---|
| Lemma R and Remarks (ii)-(iv) | correct [P] |
| Remark (i) (which trees are used) | imprecise; correction C1 |
| Corollary 1 (isotropy) | correct [P] |
| Corollary 2 (sign variation) | correct [P]; small wording point on clusters (C2) |
| Corollary 3 (subspace form, g_m, DP) | correct [P]; DP `gbound` correct, and my own DP agrees with brute force [X] |
| Corollary 4 (positivity counts) | correct [P] |
| Lemma R', Corollary 5 (Gordan test) | correct [P]; the dimension formula for R_m is not justified (C3) |
| DIRK (17,28): at least 18-z positive, 9-z negative weights | correct [P, given the quoted dimension d_8 >= 9] |
| DIRK (16,25): at least 15-z_Q positive, 7-z_Q negative values of b_i Q(c_i) | correct under c_1 = 0 (first stage explicit); without it, needs the correction C4 |
| counting claim | correct for a pattern with 15/9 (resp. 18/9) signs; **wrong as written in Section 1 for a fully alternating pattern** (C5) |
| numbers of Sections 2 and 3 | reproduced from the logs; my own program reproduces the key ones [N]; **2 of the 19 "new" family tableaux are byte-identical to the stored ones** (C6); one count in the table differs (C7) |
| four (in fact six) SOS identities | all correct [X] |
| three citations | all correct (checked against Crossref) |

## 1. Lemma R [P]

Rederived. With x = v(phi), y = v(psi), |phi|, |psi| <= k, and Q = t^j, j <= m: c^j o v(phi) o v(psi) = v(chi),
chi = phi + psi + j single vertices, and b^T v(chi) is the condition of the tree [chi] with
1 + j + |phi| + |psi| <= 1 + m + 2k = p vertices. gamma([chi]) = |[chi]| gamma(phi) gamma(psi) (leaves have density
1), and int_0^1 t^(j+|phi|+|psi|) dt / (gamma(phi) gamma(psi)) is the same number. Bilinearity finishes it. The
polynomial of A v(phi) is int_0^t P_phi = t^(|phi|+1)/((|phi|+1) gamma(phi)) = P of the forest {[phi]}, so word
columns are forest stage vectors with the stated polynomials (consistent with `defects.py`: A divides the
coefficient by the new degree, C keeps it).

Remark (iii) (well defined polynomial map): if x = 0 then int t^j P_x = b^T(c^j o x) = 0 for j <= p-1-k (trees of
<= 1+j+k <= p vertices), and deg P_x <= k <= p-1-k because 2k+1 <= p; so P_x = 0. Correct.
Remark (ii) (any A): correct, nothing about A is used. Remark (iv): matches idea A of
`../../strategy_review/NEW_APPROACHES.md` (the elementary weight vector of a tree [phi] with k+1 vertices is v(phi),
|phi| = k).

**C1 (Remark (i)).** "Only the trees whose root has two large subtrees and j leaves are used" is accurate only for
word columns (a word column is v of a forest made of leaves and at most one further tree). For general x, y in
E^f_k the trees used are all [phi + psi + j leaves] with |phi|, |psi| <= k, j <= m; the root can then have many
non-leaf subtrees. Suggested text: "the trees [phi psi bullet^j] with |phi|, |psi| <= k and j <= m (at most p
vertices); for word columns, roots with at most two non-leaf subtrees."

## 2. Corollaries

**Corollary 1 [P].** For x in H_k, P_x = 0, so both sides of Lemma R vanish against any y in E^f_k. Correct.

**Corollary 2 [P].** int Q dmu = sum b_i Q(c_i) x_i^2 = 0 for deg Q <= m is Lemma R with x = y. The sign-change
argument is the standard one and is complete: theta_r strictly between two consecutive nonzero masses of opposite
sign is never a node carrying mass, Q(nu) w_nu then has one sign, and V = 0 is covered by Q = 1. m+1 changes force
m+2 nodes. "p-2k changes" = m+1: correct.
C2 (wording): "a cluster can cancel only if it contains weights of both signs (or zero weights)". A cluster whose
nonzero weights have one sign has zero mass only if x vanishes on its live stages; adding zero-weight stages does
not allow cancellation of live stages. Suggest "only if its live stages in supp(x) carry weights of both signs".

**Corollary 3 [P].** Outside S, either b_i = 0 or every vector of F_k vanishes, so the sum over S equals the full sum,
which is 0 by Lemma R; F_k|_S is totally isotropic for the nondegenerate diagonal form diag(b_i Q(c_i)), i in S, so
dim <= min(n_+, n_-). With distinct nodes, sign(Q(c_i)) runs over all sign sequences with <= m changes (deg Q <= m;
roots can be put between nodes), and min(n_+, n_-) = min(#agree, #disagree); since the set is closed under
negation, the minimum over Q is the fewest disagreements, g_m. Clusters: equal nodes get one value of sign(Q), as
stated. Zeros at nodes: a degenerate form with n_0 zeros has isotropic subspaces of dimension up to
n_0 + min(n_+, n_-), and moving a root off a node to an adjacent gap costs at most the same 1, so zeros never help.
"If b has at most m changes on S then F_k|_L = 0": g_m = 0. All correct.
The DP `gbound` in `defects.py` (states: jumps used, current sign; clusters cost the number of stages of the wrong
sign) is correct. My own DP in `count_patterns.py` agrees with brute-force enumeration on 300 random cases [X].

**Corollary 4 [P].** For x in E^f_k, x^T diag(bQ(c)) x = int Q P_x^2 >= 0, = 0 iff P_x = 0 (Q >= 0, Q != 0 on [0,1]).
The counting statement is right, and I supply the step that the note leaves implicit: let E' be the restriction of
E^f_k to S_Q. The form on E' is PSD of rank dim E^f_k - dim H_k = k+1 (the polynomials of E^f_k are exactly P_k,
since c^j = v(j leaves) has polynomial t^j), with radical N = H_k|_{S_Q} of dimension r. For any complement W of N
in E', W is positive definite of dimension k+1, W^perp is nondegenerate of signature (n_+ - (k+1), n_-), and N lies
in W^perp and is totally isotropic, so r <= min(n_+ - k - 1, n_-). Hence n_+ >= k+1+r and n_- >= r. Correct.
The relation to `../../one_more/LEADS.md` (Q = 1; Q = t-a, a <= 0, part of its second sentence) is as stated.

**Lemma R' and Corollary 5 [P].** w(A,C) maps a forest stage vector to a forest stage vector (A wraps, C adds a leaf)
of |chi| + |w| vertices, and b w v(chi) is a tree condition with 1 + |w| + |phi| + |psi| <= p vertices whose exact
value is int w(J,t)[P_phi P_psi]. So (bw)(x o y) = int w(J,t)[P_x P_y], 0 if x or y is in H_k. Then x o x >= 0 is
orthogonal to R_m, and a row rho in R_m positive on supp(x) gives rho^T (x o x) > 0 for x != 0. Only this easy
direction of Gordan's alternative is used, which is all that is needed. The test on a linear tableau uses only
quantities defined by it (b, c, F_k, rows bw), and F_k is in H_k for a method of order p; so a positive row proves
that the linear tableau is not (the linear part of) a method of order p. Correct. "Open condition": correct for
the tableaux tested, where T is all stages but stage 1 (which is structurally outside every F_k); in general T can
grow under perturbation.
**C3.** "R_m has dimension m+1+d^_m (d^_m = dim of the row defects)" presupposes that the weight map on R_m is well
defined. By the transposed Remark (iii) this needs about 2m <= p-1, which fails for the small k used in the Gordan
tests (k = 3: m = 9 at p = 16, m = 10 at p = 17). The formula is not used anywhere; I suggest deleting it or adding
the hypothesis. (The rows actually generated by `defects.py` have dimension 20 and 23 at k = 3, from the logs.)

## 3. The two numerical consequences

**Where the dimensions come from.** (17,28): `../../dirk/order17_28/NOTES.md`, Proposition 1: d_8 = 9 at both ends.
(16,25): `../../dirk/order16/NOTES.md`, Section 1: d_7 = dh_7 = 7, d_8 = 9. Both are derived from
`../../dirk/lower/NOTES.md` (Lemma 3, Lemma E, Theorem 11; independently checked in `../dirk_lower/CHECK.md`) and
`../../dirk/lower2/NOTES.md`, Theorem 2 [Q]. I rederived the counts: p = 17, q = 8, both ends type O:
28 >= dim E_8 + 1 + dim hat-F_8 = (9 + d_8) + 1 + dh_8 >= 10 + 9 + 9; p = 16: 25 >= dim E_8 + dh_7 = 9 + d_8 + dh_7
>= 9 + 9 + 7, and the mirror, so d_7 = 7. [P, given the quoted lemmas.]
**Do they apply?** Yes. (a) d_k is the dimension of a subspace, so changes of basis in [D] do not matter. (b) A
method with 25 (28) stages is minimal (Lemma 1 of [D]) because 25 (28) is the lower bound, so [D]'s lemmas apply.
(c) The real-certificate bound needs only d_k >= 7 (resp. 9), i.e. r >= d_k - (number of excluded stages), and
Lemma E of [D] gives d_7 >= 7, d_8 >= 9 in type O (and more in type N) for every minimal DIRK method of order >= 16
(17). So the exact equality is not even needed.

**(17,28), k = 8, m = 0, Q = 1 [P].** r >= d_8 - dim(F_8 on the zero-weight stages) >= 9 - z, so n_+ >= 9 + (9 - z) =
18 - z and n_- >= 9 - z, with z = number of all zero weights. Correct as written, with no assumption on stage 1.
(Remark: with 28 stages and z = 0 this leaves only (n_+, n_-) = (18,10) or (19,9).)

**(16,25), k = 7, m = 1 [P with a hypothesis].** The note defines z_Q as the number of stages i != 1 with
b_i Q(c_i) = 0, "since F_k vanishes at stage 1, c_1 = 0". For a DIRK, c_1 = a_11, and c_1 = 0 means row 1 of A is 0;
then every word column w1, |w| >= 1, vanishes at stage 1, and a defect has empty-word coefficient 0 (all other
polynomials have no constant term), so F_k vanishes at stage 1. Correct under c_1 = 0.
**C4.** c_1 = 0 is an assumption, not a consequence. Type O at the left end (forced at 25 stages) gives an origin
row u (uA = 0, uC = 0), and F_k lies in ker u; u is a unit vector e_l (then stage l has a zero row and can be moved
to the front, so c_1 = 0 after reordering) unless u is supported on several stages with c_i = 0, e.g. a stage l with
row_l(A) = gamma row_j(A), c_j = 0. Without the assumption: for Q = t the bound holds as stated anyway (supp u is in
{c_i = 0}, so F_k on Z_t has dimension <= |Z_t| - 1 <= z_Q); for Q = 1, 1-t, t-a, a-t, z_Q must count all stages with
b_i Q(c_i) = 0 (that is, also stage 1 if b_1 Q(c_1) = 0 and stage 1 is not an origin stage). Suggested fix: state
"assume c_1 = 0 (true after reordering whenever some stage has a zero row of A)", or let z_Q count all stages.
The note's statement for the tested tableaux is unaffected: they all have a_11 = c_1 = 0, and `defects.py` computes r
directly instead of using z_Q.

My own program (`cor4_own.py`; F_k = span{w1/gamma_w - c^|w|}, a different construction from the author's) on the four
stored linear tableaux [N]: see Section 6.

## 4. The counting claim

`count_patterns.py` tests, for distinct nodes in (0,1) on the stages 2..n and the forced dimensions
(d_3..d_8 = 1,2,3,5,7,9; also d_6 = 6), Corollary 3 (g_m >= d_k), Corollary 2 for every vector of F_k in general
position (fewest sign changes after deleting any d_k - 1 stages >= m+1), and Corollary 4 with r = d_k for Q without
zeros at nodes and for Q vanishing at the worst floor(m/2) stages (double roots) [X, finite combinatorics]:

| pattern | result |
|---|---|
| (16,25): 24 stages fully alternating (12+, 12-) | **Corollary 4 fails** at k = 7 (12 < 15) and at k = 6 with one zero of Q |
| (16,25): 15+, 9-, 18 changes | all hold (d_6 = 5 or 6) |
| (17,28): 27 stages fully alternating (14+, 13-) | **Corollary 4 fails** at k = 7, 8 (14 < 18) |
| (17,28): 18+, 9-, 18 changes | all hold, with zero slack in n_- at k = 8 and in g_0 = 9 = d_8 |

**C5.** Section 1 ("A fully alternating sign sequence ... Corollary 4 ... which 24 alternating weights also allow
(k = 7: 8+2r <= 24 for r <= 8)") is wrong as written: 8 + 2r <= 24 is only the total, and a fully alternating
sequence has 12 positive weights where 15 are needed. Section 3 states it correctly with 15 positive and 9 negative
weights "in alternating order", which must mean "with as many alternations as possible" (18, not 23). With that
pattern (and 18/9 at 28 stages) the counting claim is correct: the inequalities of Corollaries 2-4 at the forced
dimensions are satisfied, so no bound follows from them by counting. Two further remarks: (i) the claim is about
these inequalities only; it does not construct a subspace that is totally isotropic for all forms at once, nor
a tableau. (ii) Status item 2 says "do not by themselves contradict any of these inequalities"; Corollary 5 is not a
counting inequality (it depends on the rows bw), so the claim should name Corollaries 2-4 only, as Section 3 does.

## 5. The SOS certificates [X]

`sos_own.py` copies the multipliers h_i from `logs/sos.log`, `logs/sos2.log`, forms sigma = -1 - sum h_i g_i in
exact rational arithmetic, and proves sigma SOS by an exact rational Gram matrix and LDL^T. For degree 2 the Gram
matrix is unique and is read off; for signed2 at d = 2 (Gram matrix not printed in the log) I found my own Gram
matrix (numerical search over the 6 free parameters, smallest eigenvalue 2.3, rounded, projected exactly).

| case | sigma | pivots | result |
|---|---|---|---|
| quad1, h = -2001/16 | (6003/8)k^2 - (30015/16)k + 9997/8 | 9997/8, 59291631/1279616 | certified |
| quad2, h = -3 | 6k^2 - 18k + 14 | 14, 3/14 | certified |
| quad3, h = -7/3 | (14/3)k^2 - (49/3)k + 46/3 | 46/3, 175/552 | certified |
| quad4, h = -3/2 | 9k^2 - (39/2)k + 11 | 11, 63/176 | certified |
| signed2, d = 1 | degree 2, 3x3 | same three pivots as the log | certified |
| signed2, d = 2 | degree 4, 6x6, my Gram matrix | all > 0 | certified |

The pivots of quad1-4 and signed2 (d = 1) agree with the log's D. Independent confirmation: the discriminants of the
four quadratics are -15, -4, -7, -23 < 0, and signed2 reduces to 2c_1^2 - 2c_1 + 7/12 = 0 with discriminant -2/3.
(As the note says, these are cases that were already settled by hand.)

## 6. Numbers of Sections 2 and 3 (logs and my own program)

From the author's logs (every line compared): the table of Section 2 (Corollary 4 shortfalls 1, 1, 1, 3 and k = 7
short by 1 and 3 at 28 stages; Gordan margins 7.2e-4 (4.8e-6), 8.2e-4 (4.7e-7), 2.5e-5, 3.4e-3; b > 0 / b < 0 counts)
and Section 3 (Corollary 4 at k = 7 fails at 16 of 19 by 1 to 4, zero slack at lines 3, 8, 13; Gordan positive at
the 13 points with k_3, k_4 = .1, .15, from 1.7e-5 to 6.6e-3 and one 5.8e-8; LP margins below 1e-10 with negative mpmath
recheck at the six others; word residuals <= 1.1e-98 at length 15) are as stated. Controls: Lemma R residuals
4.3e-88 to 1e-212, forms PSD of rank k+1, H_k = F_k: as stated.
**C6.** `fam16_L4_k0.1_0.15.txt` is byte-identical to `lin16_s25_4.txt`, and `fam16_L2_k0.1_0.15.txt` to
`lin16_s25_2.txt` (cmp, md5). So the "23 linear tableaux (4 stored, 19 built)" are 21 distinct tableaux, and
"19 further tableaux" are 17 new ones (the family at k_3, k_4 = .1, .15 contains the stored ones). The conclusion
(every tableau violates one of the two tests, neither test is violated at all) is unchanged.
**C7.** Table of Section 2, `lin16_s25_4`: "15 sign changes of b by node" is the count on the live support of F_k
(stage 1 removed); on all stages the log gives 17. The other rows use all stages (equal to the live-support count
there). Use one convention.

**My own recomputation [N]** (`cor4_own.py`, mpmath 120 digits; F_k = span{w1/gamma_w - c^|w|, 1 <= |w| <= k}, rank
from singular values; rows R_m orthonormalized in mpmath before a scipy LP; logs `logs/cor4_*.log`). All four stored
tableaux have a_11 = c_1 = 0, F_k vanishes at stage 1 and is supported on all other stages, no zero weights.

| tableau | k | d_k | b>0/b<0 | Cor. 3 (r_k, g_m) | Cor. 4: (n_+ - (k+1+r), n_- - r) for Q = 1, t, 1-t | Gordan at k = 3: dim R_m, min of the row on T |
|---|---|---|---|---|---|---|
| `lin16_s25_4` | 7 | 7 | 15/10 | 7 <= 8 | (0,3), **(-1,3)**, **(-1,4)** | 20, 7.18e-4 |
| `lin16_s25_2` | 7 | 7 | 15/10 | 7 <= 8 | (0,3), (1,1), **(-1,4)** | 20, 8.18e-4 |
| `lin17_s28_a` | 8 | 9 | 17/11 | 9 <= 11 | **(-1,2)** | 23, 2.49e-5 |
| `lin17_s28_b` | 8 | 9 | 15/13 | 9 <= 13 | **(-3,4)** | 23, 3.41e-3 |

At k = 3, d_3 = 1 in all four and Corollaries 3 and 4 hold. This reproduces the author's table: shortfalls 1, 1, 1, 3
weights and the four Gordan margins (to the printed digits). For `lin16_s25_4` the violation at Q = t is caused by
stage 1 alone (b_1 > 0, c_1 = 0): 15 positive weights in all, 14 on the stages 2..25.
A bug of my own, for the record: the first run normalized each generator w1/gamma_w - c^|w| by its own size, which
turned exact cancellations such as CA1 - c^2 (rounding noise) into spurious directions (d_3 = 4); the run kept in
`logs/v1/` is that one. The final version scales each generator by the size of its two terms.

## 7. Citations

Checked against Crossref (api.crossref.org) and the authors' pages:
- P. A. Parrilo, Semidefinite programming relaxations for semialgebraic problems, Math. Program. Ser. B 96(2) (2003)
  293-320, doi:10.1007/s10107-003-0387-5. Correct.
- J. B. Lasserre, Global optimization with polynomials and the problem of moments, SIAM J. Optim. 11(3) (2001)
  796-817, doi:10.1137/S1052623400366802. Correct.
- H. Peyrl, P. A. Parrilo, Computing sum of squares decompositions with rational coefficients, Theor. Comput. Sci.
  409(2) (2008) 269-281, doi:10.1016/j.tcs.2008.09.025. Correct.
The "[from memory, not verified]" marks can be removed. (Stengle's Positivstellensatz is named without a citation:
G. Stengle, A nullstellensatz and a positivstellensatz in semialgebraic geometry, Math. Ann. 207 (1974) 87-97; I did
not verify this one.)

## Files

- `cor4_own.py`: d_k, support, Corollary 4 counts, Corollary 3 bound and the Gordan LP, from my own construction of F_k.
- `count_patterns.py`: the counting claim (Section 4).
- `sos_own.py`: exact recheck of the six identities (Section 5).
- `run_all.sh`: the runs; `logs/`: their output (copied from `~/rk_chk_real_a`).
