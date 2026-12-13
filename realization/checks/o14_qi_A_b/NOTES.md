# Test B for right ends of type B: N3 Lemmas 1 and 2 re-derived (inventory item Q3, Task A)

Date: 2026-12-13. One AI agent; not checked by anyone else, not peer reviewed. Laptop only (each run under a minute,
under 30 MB). I did not read `../o14_qi_A_a/` or the earlier checks of the gamma ends before writing Sections 1-8.

Labels: [P] proved here by hand; [X] exact computation over Q; [M] computation over a finite field (evidence, not a
proof); [Q] quoted, with location; [R] rerun or read of someone else's code without own re-derivation.
Sources: [N2] = `../../one_more/order14_proof2/NOTES.md`, [N3] = `../../one_more/order14_proof3/NOTES.md`,
[N5] = `../../one_more/order14_proof5/NOTES.md`, [SP] = `writeup/proof/short_proofs.tex`,
[O16E] = `../order16_end/CHECK.md`, [README] = `cgpt/order14-24/README.md`.

## 0. Results

1. **[P] N3 Lemma 1 is correct** under explicit hypotheses (Section 2): if the right end has z' = 10 and type B,
   the double node x~ of its middle block S is a root of q(y) = det[(t-y)u1, (t-y)u2, Ju1, Ju2, K] (coordinates in
   U_7(12)). **New [P]:** the simple node z~ is a root too, so q is identically 0 or q = kappa (y-x~)(y-z~),
   kappa != 0, with no root at infinity (Section 5).
2. **[P] N3 Lemma 2 is correct** (Section 6). Its proof can be shortened, and the statement strengthened:
   at y = x~, *every* relation (t-y)u_s + J u_p + k K = 0 has u_s != 0 and satisfies condition (i)
   (rank(u_p, Ju_s, K, Ju_p, tu_p) <= 4), whatever the dimension of the kernel; condition (ii) holds in the joint
   form rank(Ju1, Ju2, u_s, K, Ju_s) <= 3 whenever u_p is a nonzero multiple of u_s and x~ != z~; and if all three
   nodes of S coincide, the kernel at x~ has dimension >= 2, so the hypothesis "the kernel is a line" of Lemma 2
   already excludes that case.
3. **[P] B-block facts used** (Section 4), all at the right end: Z = 0 on S (from z' = 10 and type B, using only
   the right end's own rows), hence A^2 = 0 = [C,A] on S ([N2] Lemma 2), A != 0 on S ([N5] Section 8), hence
   rank one and the node structure (x~, x~, z~) or (x~, x~, x~). Plus the cut dimensions dim U_6(12) = 2,
   dim U_7(12) = 5, dim U_7(15) = 2 with K in U_7(15), and injectivity of polynomials on T_7(12), which need
   Piv F_7 in {2..12} at the left (true for P4, z = 11, and Gb, z = 10, by Q1, quoted). The left state is not used.
   **README Sections 1, 2 and 5 (checked twice) contain every one of these facts with proofs that use only the
   right end's z' = 10 and type B plus the cut dimensions; Section 9 is not needed.** README states them under its
   standing assumption of non-gamma ends; I checked step by step that nothing in those proofs uses the left end's
   state (Section 7). README Section 5's extra claim "the three nodes are not all equal" uses B-B rigidity and does
   not transfer to a gamma left end; Lemmas 1, 2 do not need it.
4. **Implementations** (Section 8): `order14_proof5/ends.py` testB, `order14_gamma_p4/p4lib.py` testB and
   `cgpt/order14-24/bb/gb/check.py` (part B) test **exactly Lemma 2 (i) in the branch that decided P4 and Gb**
   (kernel a line, u_s, u_p independent). In the other branches they test a necessary condition that is
   **weaker or equal** (parallel branch: only w = u1, u2; EXAMINE cases left undecided; a root at infinity
   tested in addition). No branch rejects a configuration that the lemmas allow. [P, by reading]
5. **Controls [M]** (Section 9): 4,285 genuine type-B halves over F_q (21 primes 19..107, all four states,
   built with `../order14_lower_closed/halves.py`, all dimensions recomputed with own code): every intermediate
   statement and both lemmas hold at every half; the strengthened statements hold; the transcribed implemented
   tests recognize every half, and the logic of check.py never excludes one. Negative controls: q never vanishes
   at a non-node value (q has exactly the two node roots); at the simple-node root the Lemma 2 condition fails in
   the large majority of halves; genuine halves whose middle block is not of type B are rejected; the Gb left
   end at check.py's place fails test B with my own code, with the same quadratic as check.log.

## 1. Setting and notation

A minimal generalized tableau (A, C, eta, b) with 24 stages and order 14, h = 0 ([README] Section 1 [Q, checked
twice]). E_k, F_k (columns), hat-E_k, hat-F_k (rows) as in [SP]; V_k = t P_{k-1}; J = integration from 0;
B(f,g) = int_0^1 f(t) g(1-t) dt, so B(t^i, t^j) = i! j!/(i+j+1)!, symmetric, B(Jf, g) = B(f, Jg) and
B(tf, g) = B(f, (1-t)g). K = t - 27t^2 + 225t^3 - 825t^4 + 1485t^5 - 1287t^6 + 429t^7.
T_k(s) = columns of E_k vanishing on stages 1..s, U_k(s) their polynomials. A prime refers to the right end read
backwards (reflected tableau of [SP] lem:reflection, stage i <-> 25-i, node c <-> 1-c).
**Left end:** any end with Piv F_7 contained in {2, ..., 12} (for a gamma end: z = 10 (Gb) or z = 11 (P4), [N5]
Section 5 [Q], item Q1 of the inventory). U = U_6(12), U_7 = U_7(12), basis u1, u2 of U.
**Right end:** d'_4 = 3, z' = 10 (Piv F'_7 = {2..10}), type B (dim T'_5(9) = 2, T'_5(11) = 0). Its state is not
used, so this includes a Gb end placed at the right (z' = 10, type B, dim V = 2 by [N5] Section 5 [Q]).
S = left stages 13, 14, 15 =
reflected stages 12', 11', 10'. A_S, C_S = blocks of A, C on S. x~ = double node, z~ = simple node of S in the
left time (x~ = 1 - x' with x' the node of the right end, as in [N3]).
pi: T_7(12) -> K^3, x -> (x_13, x_14, x_15).

## 2. Statements checked

[N3] Section 2, quoted: "U_7(12) maps onto S with a kernel of dimension 2 that contains K; U maps injectively. On
S, J has rank 1 and J^2 = 0. **Lemma 1.** If the right half has type B, then y = x~ is a root of
q(y) = det[(t-y)u1, (t-y)u2, J u1, J u2, K] (in U_7(12), of dimension 5; degree at most 2 in y).
**Lemma 2.** Let the kernel of these five vectors be a line, a(t-y)u_s + bJu_p = kK with u_s, u_p != 0. (i) If
u_s, u_p are independent, then u_p, J u_s, K, J u_p, t u_p are dependent. (ii) If they are parallel, then J w, u_s,
K, J u_s are dependent for every w in U." (Lemma 2 is applied at y = x~.)

## 3. Cut dimensions at s = 12, 15 [P from README Section 1, checked twice]

[README] Section 1 gives dim T_7(s) = 17 - s + #{i in Piv F'_6 : i > 24-s} and dim T_6(s) = 14 - s +
#{i in Piv F'_7 : i > 24-s}. Its proof uses only d_5, d_6, d_7 = 5, 7, 9 at both ends and h = 0, not the states.
With Piv F'_6 = {2..8} ([O16E] Section 3, Lemma 2, for any opening with d'_4 = 3) and Piv F'_7 = {2..10}:
dim T_7(12) = 5, dim T_7(15) = 2, dim T_7(16) = 1, dim T_6(12) = 2. The end column spans T_7(16) and has
polynomial proportional to K ([README] Section 1), so K is in U_7(15). Since Piv F_7 is in {2..12} at the left,
F_7 meets T_7(12) only in 0, so the polynomial map (injective modulo F_7 by lem:sep) is an isomorphism
T_7(12) -> U_7(12), and likewise T_7(15) -> U_7(15), T_6(12) -> U_6(12) (F_6 has pivots 2..8). Hence:
- (L1) dim U = 2, dim U_7(12) = 5, dim U_7(15) = 2, K in U_7(15), K'(0) = 1 so K is not in t^2 P.
- (L2) Every f in U_7(12) has a unique column x_f in T_7(12); x_{(t-y)u} = (C-y)x_u and x_{Ju} = A x_u for u in U
  (both are in E_7 and vanish on 1..12). A linear relation among polynomials of U_7(12) holds for their columns.
- (L3) pi is defined on U_7(12) through (L2). Its kernel is U_7(15) (dimension 2, contains K), so pi is onto K^3.
  For u in U: pi((t-y)u) = (C_S - y) pi(u), pi(Ju) = A_S pi(u) (A strictly lower triangular, x_u = 0 on 1..12).

## 4. The B-block at a right end of type B [P]

**(B1) Z = A^2 - CA + AC vanishes on S.** In the reflected tableau ~: a column x in ~T_5(9) has polynomial f;
~Z x has an expression of length <= 7 with polynomial J^2 f - tJf + J(tf) = 0 (since tJ - Jt = J^2), so it lies in
~F_7, and it vanishes on stages 1..10. As Piv ~F_7 = {2..10} (z' = 10), ~Z x = 0. ~T_5(9) has dimension 2 and
~T_5(11) = 0 (type B; Piv ~F_5 = {2..6} by lem:six, so columns and polynomials agree), so evaluation at stages 10,
11 is bijective on ~T_5(9): there are x1 with (x1_10, x1_11) = (1, 0) and x2 vanishing on 1..10 with x2_11 = 1.
~Z is strictly lower triangular: (~Z x2)_12 = ~Z_{12,11}, (~Z x1)_11 = ~Z_{11,10}, (~Z x1)_12 = ~Z_{12,10} +
~Z_{12,11} x1_11 give ~Z = 0 on {10,11,12}. By [SP] (eq. reflection), Pi Z Pi = ~Z^T, so Z = 0 on S.
Only the right end's own rows are used, not the columns of the left end (unlike [N2] Section 2, which uses both ends).

**(B2) A_S^2 = 0 = [C_S, A_S]** ([N2] Lemma 2; [README] Section 2, second paragraph): on consecutive stages the
block of A^2 is A_S^2, so Z = 0 on S reads [C_S, A_S] = A_S^2. Then [C_S, A_S^j] = j A_S^{j+1}. If A_S^m != 0 =
A_S^{m+1} with m >= 2, A_S^m lies in the image and in the kernel of ad C_S, which is diagonal on matrix units, so
A_S^m = 0: contradiction. So A_S^2 = 0 and [C_S, A_S] = 0. (Divisions by j <= 2 only.)

**(B3) A_S != 0** ([N5] Section 8; [README] Section 5): if A_S = 0, then for u in U, A x_u vanishes on 1..15, so
JU lies in U_7(15). Both have dimension 2 (J is injective), so K is in JU, inside t^2 P: contradiction with (L1).
Uses the left U (dimension 2), not the right V.

**(B4) Structure.** A_S^2 = 0 and A_S != 0 on a 3-dimensional space give rank A_S = 1. A_S commutes with the
diagonal C_S, so a nonzero entry a_ij (i, j in S) needs c_i = c_j. Either all three nodes are equal (C_S = x~ I), or
two coupled stages share a node x~ and the third has z~ != x~; then A_S = 0 on the z~-eigenline, and there is a
basis G, e*, F of K^3 with A_S e* = G, A_S G = A_S F = 0, C_S = diag(x~, x~, z~) on it. im A_S = <G>,
ker A_S = <G, F>, im(C_S - x~) = <F>, ker(C_S - x~) = <G, e*>, im(C_S - z~) = <G, e*>.

## 5. Lemma 1 [P], and the second root

*Proof.* All five vectors lie in U_7(12) (L2). Case x~ != z~: U meets pi^{-1}<G, e*> in a line at least (codimension
one in K^3, dim U = 2); take u* != 0 there. Likewise w != 0 in U with pi(w) in <G, F>. At y = x~:
pi((t-x~)u*) = (C_S - x~) pi(u*) = 0 and pi(Jw) = A_S pi(w) = 0, so (t-x~)u*, Jw and K lie in ker pi = U_7(15), of
dimension 2. A nontrivial relation among these three gives a nontrivial relation among the five vectors, since
u*, w != 0 and u1, u2 is a basis. Case x~ = z~: pi((t-x~)u) = 0 for all u in U, and some w != 0 in U has
A_S pi(w) = 0 (ker A_S has codimension one); (t-x~)u1, (t-x~)u2, Jw lie in the 2-dimensional kernel. QED

**Second root [P, new].** If x~ != z~, then q(z~) = 0: pi((t-z~)u) = (C_S - z~)pi(u) and pi(Ju) are in <G, e*>
for u in U, and pi(K) = 0, so all five vectors lie in pi^{-1}<G, e*>, of dimension 2 + 2 = 4. Since deg q <= 2:
**q is identically 0, or q = kappa (y - x~)(y - z~) with kappa != 0** (exact degree 2, no root at infinity). If
x~ = z~ and q is not identically 0, the root x~ may be simple. (Controls, Section 9: the two roots are always
1 - x' and 1 - z'.)

## 6. Lemma 2 [P], with a shorter proof and stronger statements

Let y = x~ and let (t - x~)u_s + J u_p + k K = 0 be any nontrivial relation (u_s, u_p in U).

(a) **u_s != 0** for every nontrivial relation at any y: otherwise J u_p = -kK; J u_p is in t^2 P and K'(0) = 1,
so k = 0 and J u_p = 0, u_p = 0 (J injective), and the relation is trivial. So the EXAMINE case "u_s = 0" of the
programs never occurs.

(b) **If x~ != z~, then pi(u_s) is in <G, e*> and A_S pi(u_p) = 0.** Apply pi: (C_S - x~)pi(u_s) = -A_S pi(u_p).
The left side is in <F>, the right side in <G>, and <F> meets <G> only in 0.

(c) **Condition (i) holds for every relation** (kernel of any dimension; u_s, u_p independent, parallel, or
u_p = 0). If x~ != z~: by (b), pi(Ju_p) = 0, pi(K) = 0, pi((t - z~)u_p) = (C_S - z~)pi(u_p) is in <G> because
pi(u_p) is in ker A_S = <G, F>, and pi(Ju_s) = A_S pi(u_s) is in <G>. So some nontrivial combination
alpha (t - z~)u_p + beta J u_s lies in ker pi; with K and J u_p that is three vectors in a 2-dimensional space, and
the resulting relation among u_p, Ju_s, K, Ju_p, tu_p is nontrivial (if the coefficient of the combination is
nonzero, (alpha, beta) != 0 gives a nonzero coefficient on tu_p or Ju_s). If x~ = z~: C_S = x~ I, so applying pi
to the relation gives A_S pi(u_p) = 0, and (t - x~)u_p, J u_p, K lie in ker pi. In both cases
rank(u_p, Ju_s, K, Ju_p, tu_p) <= 4. This proves Lemma 2 (i) without the hypotheses "kernel a line" and
"u_s, u_p != 0", and without identifying u_s, u_p with u*, w as [N3] does.

(d) **If x~ = z~, the relations at x~ form a space of dimension >= 2.** pi maps the five vectors into
im A_S (dimension 1), so they lie in a 3-dimensional subspace of U_7(12). Hence the hypothesis of Lemma 2 (the
kernel is a line) implies x~ != z~, which [N3]'s proof uses implicitly.

(e) **Condition (ii), joint form.** Let x~ != z~ and u_p = lambda u_s with lambda != 0. By (b), A_S pi(u_s) = 0
and pi(u_s) is in <G, e*>, so pi(u_s) is in <G>. pi(J u_s) = 0 = pi(K), and pi(J u1), pi(J u2) are in
im A_S = <G>. So J u1, J u2, u_s, K, J u_s all lie in pi^{-1}<G>, of dimension 3:
**rank(J u1, J u2, u_s, K, J u_s) <= 3**, which implies [N3]'s "J w, u_s, K, J u_s dependent for every w in U".
With the kernel a line, (d) gives x~ != z~, so (ii) holds under [N3]'s hypotheses.

(f) **u_p = 0** at some y means (t - y)u_s = -kK with k != 0, i.e. K/(t-y) is in U and y is a nonzero root of K
(K/t has constant term 1 and U is in V_6). Then (i) is trivial and the lemma gives nothing; this is the
programs' EXAMINE case "u = 0". It is exactly the condition of testP.

**Verdict:** [N3] Lemma 2 is correct; its proof of (i) ("u_s = u*, u_p = w up to factors; (t - z~)w and Ju* are
multiples of G in S, and Ju* != 0 ...") is correct but uses more than needed (the remark Ju* != 0 is not needed
for the dependence, and "u* = G = w" is loosely stated); (ii) is correct as stated.

## 7. Are these facts in README Sections 1, 2, 5, 9 (checked twice)?

| fact | README | transfers to a gamma left end? |
|---|---|---|
| (L1) dimensions at s = 12, 15; K in U_7(15) | Sec. 1 (formulas for T_6, T_7; end column ~ K) | yes: the formulas use only the right end's pivots; T_7(s) = U_7(s) needs Piv F_7 in {2..s} at the left (README writes "for s >= 10" assuming z = 10; with z = 11 it holds for s >= 11, enough for s = 12, 15) |
| (L2), (L3) polynomial identification, pi | Sec. 1 ("polynomial identification on this tail"), Sec. 2 | yes, same condition |
| (B1) Z = 0 on S | Sec. 2 first paragraph (rows of the B end ending at 14, 15), Sec. 5 ("The same holds on S using the reflected end") | yes: only the right end's rows and its z' = 10 |
| (B2) A_S^2 = 0 = [C_S, A_S] | Sec. 2, second paragraph | yes |
| (B3) A_S != 0 | Sec. 5 ("if A_S = 0, J U_6(12) in U_7(15) ...") | yes: uses dim U_6(12) = dim U_7(15) = 2, true for P4 and Gb (Section 3) |
| (B4) rank one; basis G, e*, F | Sec. 5 (rank one; bases g, e, h) | yes, except the exclusion of three equal nodes, which uses B-B rigidity (the mixed exclusion against a type-B end) and does not transfer; not needed (Section 6 (d)) |
| Lemmas 1, 2 themselves | not stated; Sec. 9's identities (C-D)W = M AW + vK are a B-B relative of Lemma 1's relation | Sec. 9 is not needed |

So the B-block facts are covered by README Sections 1, 2, 5 [Q, checked twice], given that their proofs are read
with the right end only. Note the circularity risk, and why it does not arise: README Section 1 states that its
pivot sets "use the exclusions of gamma and d_4 = 4", i.e. the results that test B serves; the facts above use only
the right end's pivots (which the list of right ends provides: z' = 10) and Piv F_7 in {2..12} at the left
(from the gamma reduction Q1), so no use of the gamma exclusion enters.

## 8. The implemented tests compared with the lemmas [P, by reading; transcriptions run in Section 9]

The necessary condition proved above, for a right end of type B: **some root y of q (over the algebraic closure)
satisfies: every relation at y satisfies (i); and if some relation has u_p a nonzero multiple of u_s, then the joint
(ii) holds; moreover q = 0 or q has two distinct roots (the double and the simple node) or the kernel at the root
has dimension >= 2.** The programs test:

| program | roots | kernel a line, u_s, u_p independent | parallel | other cases |
|---|---|---|---|---|
| `order14_proof5/ends.py` testB (F_{p^d}) | roots in the field (asserts that both lie in it), plus y = infinity if deg q < 2 | rank(u_p, Ju_s, K, Ju_p, tu_p) <= 4: **= Lemma 2 (i)** | rank(Jw, u_s, K, Ju_s) <= 3 for w = u1, u2 only: **weaker** than (ii) for all w and than the joint form | q = 0, kernel dim > 1, u = 0: EXAMINE (not a rejection) |
| `order14_gamma_p4/p4lib.py` testB (exact algebras) | the same, all roots via splitting | same | same | same |
| `cgpt/order14-24/bb/gb/check.py` part B (F_p[y]/(Q)) | asserts deg Q = 2 and Q squarefree; both roots at once | adjugate column with a0a3 - a1a2 coprime to Q (so rank 4, kernel a line, u_s, u_p independent at both roots); all 5x5 minors of (u_p, Ju_s, K, Ju_p, tu_p) coprime to Q: **= Lemma 2 (i) fails at both roots** | not implemented; excluded by the coprimality assertion | assertion errors stop the script |

Conclusions [P]:
- In the branch that decided every P4 and Gb point (independent, kernel a line; [README-gb] "no parallel or
  exceptional branch"; P4 notes Section 3.2 "always independent"), each program tests **exactly** the condition
  of Lemma 2 (i) at every root of q.
- A program rejects a configuration only if every root fails; since the double node is a root (Lemma 1) and the
  condition is necessary there (Lemma 2), **no program can reject a genuine type-B right end**.
- The parallel branch of ends.py and p4lib.py tests only w = u1, u2; this is implied by Lemma 2 (ii), hence sound,
  but weaker than the lemma (and than the joint form). It was never reached by P4 or Gb.
- EXAMINE outcomes are not rejections. (a) shows that "u_s = 0" cannot occur, and (c) shows that (i) could be applied
  even when the kernel is not a line; using these would strengthen the programs but is not needed.
- y = infinity is tested when deg q < 2; by Section 5 a type-B right end with q != 0 has deg q = 2, so this is a
  harmless extra case. Testing only roots in the field (ends.py asserts that the field contains them) is fail-fast,
  not lossy. check.py works in F_p[y]/(Q), i.e. at both (conjugate) roots in F_{p^2}; at its place Q is
  irreducible modulo p (Section 9), so this is needed and done.
- Small text remark: [README-gb] says "The minor on powers 1 through 5 ... is coprime"; check.py takes the gcd over
  all 5-column minors until it becomes 1. Same conclusion; the text should say "a minor".

## 9. Controls [M]

`code/controls.py` (one prime and one state per run, `code/run_all.sh`, logs `logs/controls_<q>_<state>.txt`,
summary `logs/summary.txt`). Halves are built by `../order14_lower_closed/halves.py` (imported read-only;
enumeration and stage-by-stage construction only). Everything else is own code (`code/fq.py`, `code/lemmas.py`):
words of length <= 7, F'_k, Piv F'_7, U'_k(s), the type, the left data, the row model, and the lemma checks.

**Row model [P, used by the controls].** A left column x in T_7(12) is, reversed, a row rho on the 12 stages of
the reflected right half H with rho . col(w) = B(f, poly(w)) for every word w of H with |w| <= 6 (pairing of
lengths 7 + 6 = 13), and this determines rho (the columns of ~E_6 span all 12 coordinates since dim ~E_6 = 14 and
dim ~T_6(12) = 2). Left A, C act as rho -> rho ~A, rho -> rho (I - ~C) ([SP] lem:reflection). The left data are
U_7(12) = Ann_{V_7}(U'_6(12)) and U = Ann_{V_6}(U'_7(12)) (all cuts). So a single genuine right half H determines
U, U_7(12), pi and the block, and the lemmas can be tested on it without a left partner (which cannot exist).

Per half, all checked with own code: dims of F'_2..F'_7 = 1, 2, 3, 5, 7, 9, Piv F'_7 = 2..10, dim U'_6(12) = 2,
dim U'_7(12) = 5 with K inside, dim U'_5(9) = 2, U'_5(11) = 0; dim U = 2, dim U_7 = 5, U + tU + JU + K in U_7;
rho_f exists and is unique for f in U_7 (words <= 6) and f in U (words <= 7); rho_K is a multiple of the end
coordinate; rho_{Jf} = rho_f ~A and rho_{tf} = rho_f (I - ~C); ~Z x = 0 for the two columns of ~T_5(9); the block:
Z = 0, A^2 = 0, [C,A] = 0, A != 0, rank 1; pi has rank 3 on U_7, rank 2 on U, kernel of dimension 2 containing K;
Lemma 1 at x~ = 1 - x'; the second root z~; Lemma 2 at x~ for every relation (basis and random combinations) incl.
the strengthened (a), (c), (e); the transcribed ends/p4lib testB and check.py logic (`lemmas.testB_ends`,
`lemmas.testB_gb`).

Results (`logs/summary.txt`): every check passed at all 4,285 type-B halves (I alpha 1,140, I beta 1,067,
II alpha 1,072, II beta 1,006). q never vanished identically and always had exactly the two roots 1 - x', 1 - z'.
At x~ the relation space was always a line with u_s != 0; u_s, u_p independent and (i) true in 4,236 halves;
u_p = 0 in 49 halves, each with (t - x~)u_s proportional to K, all at the primes 53, 71, 89, 101, 107, which are
exactly the primes of the list at which K/t has roots in F_q (6 (f)). The transcribed ends/p4lib test recognized
4,237 halves and returned EXAMINE at x~ and False at z~ for 48 (not a rejection); it never returned all False.
The check.py logic never returned 'excluded' (49 halves would stop at its independence assertion).
No parallel relation, no kernel of dimension > 1 and no three equal nodes occurred, so those branches rest on
the proofs and on the planted abstract configurations of `code/abstract.py` (CHECK.md item 9).

**Negative controls.** (1) q at the simple node: zero, as proved in Section 5 (so the useful negative is that q has
no other root: q has exactly two distinct roots in every half). (2) The Lemma 2 condition at the simple-node root
z~, where the lemma claims nothing: it fails at most halves, so the condition discriminates between the roots.
(3) Genuine halves that are not of type B (U'_5(11) != 0, from the same builder; 85): the 83 whose block still has
Z = 0 behave like type B (they satisfy the hypotheses (B1)-(B4) of the proofs, so they are further positive
controls of the lemmas); the 2 whose block has [C,A] != 0 are rejected by test B at both roots. (4) The Gb left
end at check.py's place (prime 1000039, k = 794614, c = 228351; own construction of U = <J^2 q, mq> and U_7
from the formulas of [README-gb]): my q(y) equals the quadratic of `cgpt/order14-24/bb/gb/check.log`
(-231832y^2 + 463124y - 376810); it is irreducible modulo p, and at its root in F_{p^2} the kernel is a line, u_s,
u_p are independent and rank(u_p, Ju_s, K, Ju_p, tu_p) = 5: test B fails (`code/gbplace.py`, `code/ext2.py`,
`logs/gbplace.txt`). This is an independent recomputation of check.py's part B at the place [M]; the transfer to
characteristic 0 is check.py's argument and is not checked here.

Not exercised by genuine halves: the parallel branch, a kernel of dimension >= 2 at x~, and three equal nodes.
These rest on the proofs and on `code/abstract.py` (planted linear-algebra configurations, `logs/abstract.txt`).

## 10. Reproduction

    cd code
    ./run_all.sh                       # 84 short runs (one prime, one state each); writes ../logs/controls_*.txt
    python3 summarize.py               # ../logs/summary.txt
    python3 gbplace.py                 # ../logs/gbplace.txt
    python3 abstract.py                # ../logs/abstract.txt
    python3 exact_facts.py             # ../logs/exact_facts.txt (B(K, V_6) = 0, B(K,1) = 1/56, tJ - Jt = J^2, adjointness)
Run times: each control run 1-35 s on one core (largest: q = 107, II alpha, 33 s, 22 MB).

Pure Python 3 (no python-flint on the laptop; the original ends.py and p4lib.py need python-flint and were not
executed, their logic is transcribed in `lemmas.py`). halves.py is imported from `../order14_lower_closed/`
(read-only).

## 11. Open

- The list of right ends (z' = 10 with type A or B, or P4) and the necessity of testA and testP (rest of Q3) were
  not part of this task.
- Q1 (gamma reduction; it gives Piv F_7 in {2..12} at the left) is quoted.
