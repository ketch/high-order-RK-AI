# Check A of ChatGPT's certificate "Gamma Gb at a single place" (order 14, 24 stages, linear problems)

Date: 2026-12-13. One of two independent checks (check B, `../o14_gamma_gb_b/`, was not read). Not peer reviewed,
not formalized.

Checked: `cgpt/order14-24/bb/gb/` (`README.md`, `check.py`, `rank.py`, `check.log`) = [G]. Sources read for the
quoted inputs: [N5] = `../../one_more/order14_proof5/NOTES.md` (Sections 1-6, `ends.py`, `logs/gbtest.txt`),
[N3] = `../../one_more/order14_proof3/NOTES.md` (Sections 1, 2: Lemmas 1, 2), [P4] =
`../../one_more/order14_gamma_p4/NOTES.md` (Sections 1, 2), [C] = `../order14_lower_closed/CHECK.md` (items 13-17),
[N1] = `../../one_more/order14_proof/NOTES.md` (Lemma 1 only), [N2] = `../../one_more/order14_proof2/NOTES.md` (not reread).

Labels: [P] proved by hand here; [X] exact computation (over Q, or of a finite-field quantity that the argument
uses as such), own code unless stated; [R] author's program read line by line; [Q] quoted, not rechecked here
(location given). [M] and [N] are not used for any verdict.

Notation (as in [G] and [N5]): q = t(t-1)(t-1/2)(t-k) (normalized variable, unit c_4 = c_5 = 1), J = integration
from 0, g = J^2 q, m = t^2 - s t + p, b = m q, U = U_6(12) = <g, b>, U_7 = U_7(12), K = t - 27t^2 + ... + 429t^7,
B(f, h) = int_0^1 f(1-t) h(t) dt, U' = W_6(12) (the right end's U in the reflected variable), l = 1000039,
cubic = 18k^3 - 39k^2 + 25k - 3, d, P, S as in [G]. "Place": the valuation of an algebraic closure of Q_l, with
residue field the algebraic closure of F_l.

## 1. Verdict

**The certificate is correct [P, X, given Q].** Every computational claim was reproduced, the key exact steps were
recomputed with different code (python-flint instead of SymPy, other minors, another elimination route, Rabin's
irreducibility test), and each step that passes from the place to characteristic zero was checked by hand. No
step assumes that a rank commutes with reduction without a unit minor. No error was found. The result rests on the
quoted inputs of Section 3 (the reduction of a gamma end to P4 and Gb, the list of right ends, and the necessity of
testA, testB, testP), which were checked earlier ([C] items 13-17) and are not rechecked here.

Problems found (none affects the conclusion):
1. *Cosmetic.* `check.log` ends with a line `elapsed ... peak bytes ...` that `check.py` does not print (it came from
   a wrapper that is not in the folder). All other lines agree with the rerun (timings aside).
2. *Wording.* "Any algebraic solution can be embedded ..." [G]: all quantities that the tests use (k, c, the
   roots y of the testB quadratic, the roots Y of K/t, U, U_7, U') are algebraic over Q once R(k) = 0 and
   E_i(k, c) = 0 hold with E_i(k, .) not identically 0, so the statement is right; for data of a hypothetical
   right end that the tests do not use, one may embed into the completion C_l instead (it has infinite
   transcendence degree), so nothing depends on algebraicity.
3. *Not stated in [G] or [N5].* testP covers a right P4 end because [P4] writes w* as K/(t-(1-Y)) with Y a root
   of K/t; this is a root again since K/t is invariant under t -> 1-t [X]. testP runs over all six roots, so it is
   covered either way.
4. *Redundancies, harmless.* The guard k != 1 is not needed (Section 2, item 4); the row Jb in the p = 0 case of
   `rank.py` is in the span of the other rows (Jb = mJq - m'g + 2Jg), so it adds nothing. The multiplicity 22 of the
   factor k in [G] depends on the choice of E_0 (12 with my choice); only the set of factors matters.

## 2. Claims

| no. | claim of [G] | verdict | how |
|---|---|---|---|
| 1 | Rerun: `check.py` (which runs `rank.check`) reproduces `check.log` | **correct** | [X] laptop, Python 3.13.9, SymPy 1.14.0, assertions on: same output (`logs/rerun_check.txt`), 1.6 s, peak resident memory 69 MB. `rank.py` alone defines a function and prints nothing |
| 2 | Setup: q, m, g, b, J in normalized coordinates; U = <g, b>; guards k(k-1)(cubic) != 0 | correct, with [Q] | [Q] [N5] Sections 3, 5 (opening II: c_6 = c_7 = k, k not 0 or 1; the cubic is the "special q", excluded separately in [N5] Section 5, [C] item 14). [R] the coefficient lists in `check.py` (index i stands for t^(i+1)) match q, J, the products |
| 3 | dim U_7 = 5; U_7 contains g, tg, Jg, b, tb, Jb, K, and mJq; U_7 ∩ t^2P has dimension 4 | **correct** | [Q] dim U_7(12) = 17 - 12 - [z > 12] = 5 with z = 10 ([N5] Section 5), K in every U_7(s) ([N5] Section 2). [P] U, tU, JU lie in U_7(12). [X] the identity J(mq) = mJq - m'J^2q + 2J^3q (`gbsetup.py`). [P] K has linear coefficient 1, so U_7 is not in t^2P and the intersection has dimension 4 |
| 4 | `rank.py`: rank(g, tg, Jg, mJq, tb) <= 4 on powers 2..7 is necessary; p = 0 is impossible under the guards; for p != 0, dp = P, ds = S; gcd(d, P) = 1 | **correct** | [R] `rank.py`: Rabinowitsch saturation, membership tests in exact SymPy Groebner bases over Q. [X] own derivation without Groebner bases (`sp_derive.py`): W = <g, tg, Jg> has dimension 3 for every k; rank <= 4 iff lam·mJq + mu·tb ∈ W; det[W, A1, A2, A3] = -k^2 (lam + 2mu) Q2(lam, mu)/3483648000 with Q2 = cubic·(lam^2 + 21 lam mu) + 18(106k^3 - 231k^2 + 133k - 15) mu^2. On lam = -2mu: p = P/d, s = S/d when d != 0; when d = 0 the system is inconsistent. On Q2 = 0: p = 0 wherever a 5x5 minor is nonzero, and at the remaining points (k a root of 12k^3 - 32k^2 + 51k - 7) the system is inconsistent. p = 0 directly by resultants in s: all solutions have k = 0 or cubic(k) = 0. So the guard needed is k·cubic != 0 (the cubic is essential, k - 1 is not), and the result agrees with `rank.py`. [X] gcd(d, P) = 1 (FLINT, `elim.py`) |
| 5 | E_i(k, c) = 6x6 minors of g, tg, Jg, dmJq, db, K(ct)/c are necessary; the gcd of the resultants Res_c(E_0, E_i) is (factors dividing P)·R, R irreducible of degree 66 | **correct** | [P] six vectors in the 5-dimensional U_7; a common root c of E_0(k0, .), E_i(k0, .) makes the Sylvester matrix singular, so every candidate k0 is a root of the gcd. [X] FLINT (`elim.py`): the five rows have rank 5 for every k (gcd of their 5x5 minors is 1); expansion along the K row, E_0 omitting t^1; gcd of the six nonzero resultants = const·k^12·R, R of degree 66, **equal to the R of [G]** (coefficient lists identical, compared exactly). Irreducibility over Q: FLINT factorization, and independently Rabin's test modulo 1000037 (R stays of degree 66 and is irreducible over F_1000037, `irred.py`; control: the same test rejects R modulo 1000039) |
| 6 | "Necessary projection": every characteristic-0 candidate has R(k) = 0 or a factor of P vanishing, and the latter is excluded | **correct** | [P] the only factor besides R is k; k = 0 is excluded by the guard (and would give p = 0). More generally P(k) = 0 with d(k) != 0 gives p = 0, excluded by item 4 |
| 7 | Embedding: k goes to the Hensel lift of the simple root 794614 of R mod l | **correct** | [X] l is prime; R mod l has degree 66 (unit leading coefficient), its only root in F_l is 794614, simple (`place.py`; factor degrees 1, 3, 16, 46). [P] the Hensel lift alpha lies in Z_l; R irreducible gives Q(k0) ≅ Q(alpha); extend to the finitely generated field of the candidate (see problem 2) |
| 8 | c is integral; its residue is forced to 228351; d is a unit | **correct** | [P] the rows have entries in Z_(l)[k] (denominators 2, 3, ..., 8 and d, a unit), so E_i(k0, c) has coefficients in Z_l and reduces to the polynomial computed at k = 794614; one E_i keeps degree 6 in c there, so its leading coefficient is a unit and c is integral; the residue is a common root of all reductions. [X] own recomputation at the place: degrees (6,6,6,6,6,6,5), gcd c + 771688 = c - 228351; d, k, k-1, cubic nonzero mod l. So c is a unit and the physical coordinates (coefficient i divided by c^i) are integral |
| 9 | Ranks 2 and 5 of U and U_7 at the residue; a unit minor gives coordinates on the lifted spaces; U' has dimension 2 from a rank-4 minor of the pairing | **correct** | [P] the ranks are the maximal possible ranks in characteristic 0 (dim U = 2, dim U_7 = 5), so a nonzero minor modulo the maximal ideal is a unit minor of a basis drawn from the generators; the pairing of U_7 with V_6 has rank <= 4 since K pairs to 0, and rank 4 at the residue gives rank exactly 4 and a kernel basis with integral entries reducing to the residue kernel. U' = annihilator of U_7 in V_6 ([Q] [N5] Section 2: U_7(s) is the annihilator of W_6(s), dimensions 5 + 2 = 7). [X] own code: ranks 2, 5 (with K: 5), pairing rank 4 |
| 10 | Test A fails: U' not in t^2P; the derivative v of the generator of U' ∩ t^2P gives rank(U', v, tv) = 4 > 3 | **correct** | [P] necessity: for U' = <Jv0', (t-w')v0'> with U' not in t^2P, U' ∩ t^2P = <Jv0'> and rank(U', v0', tv0') <= 3; the case U' ⊂ t^2P (v0' ∈ t^2P or w' = 0) cannot occur because the linear coefficient is a nonzero functional on U' (nonzero at the residue). Transfer: the char-0 generator e reduces to the residue one; rank >= 4 after reduction gives rank >= 4 in char 0. [X] own code: rank 4; control: 20 of 20 planted planes <Jv, (t-w)v> give rank 3 |
| 11 | Test B fails: quadratic -231832y^2 + 463124y - 376810; infinity impossible; cofactor column 0 gives a1a4 - a2a3 coprime to the quadratic; rank-5 minor of u_p, Ju_s, K, Ju_p, tu_p coprime to the quadratic | **correct** | [P] necessity from [N3] Lemma 1 (y = 1 - x' is a root) and Lemma 2 (i) (kernel a line, u_s, u_p nonzero and independent); both are proved in [N3] under (S), which holds here at both ends (Gb has z = 10; the right end considered has z' = 10). Transfer: the char-0 quadratic has a unit leading coefficient, so y0 is integral; the char-0 cofactor vector a(y0) reduces to a(ybar) with a1a4 - a2a3 != 0, so in char 0 the five vectors have rank exactly 4 (kernel a line spanned by a(y0)) and u_s, u_p are independent; Lemma 2 (i) would then force all 5x5 minors to vanish at y0, hence at ybar, against the gcd. The independence is proved before Lemma 2 (i) is used, as [G] says; there is no parallel or EXAMINE branch. [X] own code, another route (coordinates in a basis of U_7, roots in F_{l^2}, explicit kernels): the quadratic is proportional to that of [G] and irreducible over F_l; at both roots the five vectors have rank 4, u_s, u_p are independent, and rank(u_p, Ju_s, K, Ju_p, tu_p) = 5. Control: in 60 of 60 planted type-B configurations (U_7 of dimension 5, relations (t-y)u_s + Ju_p + al K = 0 and (t-z)u_p + la Ju_s + mu K = 0) the same code finds y as a root, a one-dimensional kernel, independent u_s, u_p and rank <= 4 |
| 12 | Test P fails: K/t has a unit leading coefficient; gcd of K/t with the 3x3 minors of (U, K/(t-Y)) is 1 | **correct** | [P] roots Y of K/t are integral (429 is a unit); K/(t-Y) ∈ U in char 0 makes all 3x3 minors vanish at Y, hence at Ybar, a root of K/t mod l. [X] own code: K/t mod l splits into three irreducible quadratics; at all six roots Y in F_{l^2}, rank(U, K/(t-Y)) = 3. Control: a planted plane <K/(t-Y0), random> gives rank 2 at Y0, for each of the six roots |
| 13 | "Each necessary vanishing in char 0 gives a vanishing after reduction" | **correct** | [P] every char-0 condition used is the vanishing of polynomials with Z_l-integral coefficients in integral quantities; reduction preserves vanishing. The only ranks transferred upward (U, U_7, pairing, kernel in B) are maximal ones, witnessed by unit minors |
| 14 | The tests are the ones proved necessary in the sources | **correct, quoted** | [Q] [N5] Section 6 and [P4] Section 1 state testA, testB (via [N3] Lemmas 1, 2 (i)), testP; [G] implements exactly these (testB only in the independent branch, which is the one that occurs, item 11). The list of right ends (z' = 10 with type A or B, or P4) is [Q] [N5] Sections 4, 5 with [C] items 13, 14, 16; right ends with dim F_4 = 4 have z' = 10 ([Q] [N1] Lemma 1) and are of type A or B by definition, so they are on the list |

## 3. What is quoted (not rechecked here)

- The reduction of a gamma end to the families P4 and Gb, with the repair of the order of steps ([N5] Section 5,
  [C] item 14), and the form U = <J^2 q, m q> of Gb with distinct nodes la, ka.
- The cut dimensions (dim U_7(12) = 5 for z = 10, dim W_6(12) = 2, U_7(s) = annihilator of W_6(s), K in
  U_7(s)) ([N5] Section 2, [N1]).
- The list of right ends and the necessity of testA, testB, testP ([N5] Section 6; [N3] Section 2; [P4] Section 1;
  [C] items 15-17). [N3] Lemmas 1, 2 were read and their proofs look right, but they rest on [N3] Section 1 and
  [N2], which were not reread.

## 4. Files

`NOTES.md` (how to reproduce), `code/` (own programs), `logs/` (outputs; `logs/R66.txt` = R, one coefficient per
line, constant term first). Recommended for commit: all files in this folder.
