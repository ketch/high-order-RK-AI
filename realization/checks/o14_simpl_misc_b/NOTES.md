# Check B of ChatGPT's remaining simplifications for order 14 / 24 stages: IIβ/IIβ count, direct invertibility of the derivative pairing, organization

Date: 2026-12-14. One checker (AI agent), independent of check A (its folder was not read). Verdicts: `CHECK.md`.
Source: `cgpt/order14-24/simplifications/README.md`, sections "IIβ with IIβ", "Direct invertibility of the derivative
pairing" and "Organization" (read only; none of ChatGPT's code was run or imported; its logs and data files were read as
data). All computations here are quick laptop runs (sympy, plain Python); no workstation job.

Labels: [P] argument checked or written here; [X] exact computation here; [M] modulo a prime; [Q] quoted (location
given); [D] tally of stored data of earlier team checks (exact team computations, read as data by our own code).

## Notation

B(f, g) = int_0^1 f(t) g(1-t) dt, each argument a polynomial in its own local time; J f = int_0^t f; V_k = polynomials of
degree <= k vanishing at 0; K = t - 27t^2 + 225t^3 - 825t^4 + 1485t^5 - 1287t^6 + 429t^7, kappa = B(K, 1) = 1/56;
D_lam a = (t - lam) a' + lam a'(0) K'. U, U' (both in V_6): the planes at the two ends of a B-B bridge; L, L': their node
operators (each eigenvector has its node as eigenvalue). H(a, d) = B(a', d) - kappa a'(0) d'(0) on U x U'.
For IIβ/IIβ: tau = reflected trace on the normalization S of the moving curve C(k, X); c = physical scale; v = order at a
place; d = absolute degree of a leaf field (= number of places of a Puiseux group); "contribution" = d * v(tau) for
v(tau) > 0. Group names (zero7, oneX9, q2, ...) are those of `cgpt/order14-24/bb/round10/checks.log`.

## 1. Claim 1: IIβ/IIβ

### 1.1 Upper bound [Q, P]
deg tau <= sum p - 3 sum b = 108 + 3 * 4883 = 14757 is round ten's principal-divisor inequality (FINDINGS 240, checked
twice). The arithmetic is right [X]. It uses inequality (1) at every place and the column-sum exhaustion that makes
b = p = 0 at unlisted places; it does **not** use the exact lifting of the 4,883 ordinary poles (that part only proves
sharpness). So calling the pole identification an optional control is correct [P].

### 1.2 The 397 from team data, by own code [D, P]
`code/tally_zeros.py` reads the 78 Newton-group names (base, Puiseux string, e, d) from ChatGPT's round-10 log, and the
v(tau), v(c), v(D), v(T) values from three earlier team computations made with team code on the exact curve C:
`cgpt_o14_round10_b/logs/branch/*.log` (64 groups exact), `o14_qi_B2/logs/*.log` (oneX1, zeroX1, zeroX5, p35, p45 and
the round-7 centres exact), `cgpt_o14_round8_b/logs/ws/*.log` (round-8 groups exact, including oneX9 = 22 at relative
precision 160 and q7 = 4, which are only lower bounds in round10_b). Groups with the same (base, string, e, d, vD, vT,
vc) are matched as multisets. ChatGPT's tau and count columns are not used for the totals; they are compared at the end.
Log: `logs/tally_zeros.log`.

Result: every one of the 78 groups except three has an exact team value of v(tau), agreeing with ChatGPT's. The three
without an exact team value (q1, q6, and the quartic group z, printed as "z1" in the log) have v(tau) <= 0 in ChatGPT's
log and v(tau) = 0, 0, -2 modulo primes in round10_b [M]; they add no zero, and a lower count does not need them. The
positive contributions from team data are

| scale at the place | groups | sum |
|---|---|---:|
| c -> infinity, round-7 centres | b1 24, g1 24, bX2 8, p354 2, p361 8, p452 6, p461 16 | 88 |
| c -> infinity, round-8 bases | two1 4, two2 4, twoX1 1, zero3 8, zero7 12, zeroX12 4, zeroX13 4, zeroX4 + zeroX5 48 | 85 |
| c -> 0, round-8 bases | one3 8, oneX2 16, oneX3 24, oneX8 12, oneX9 44, inf4 12, inf5 16, infX2 8, q2/q4/q5 60, q7 24 | 224 |
| total | | **397** |

So 397 = 88 (round 7, infinite scale) + 309 (round 8 without the origin group) = 224 (c -> 0) + 173 (c -> infinity),
group by group [D]. Every positive group has v(c) != 0, so none of these places is admissible (c must be finite and
nonzero) [P].

### 1.3 The lower count and the match with 13,829 + 691 + 237 [P, Q, D]
13829 + (419 + 48) + 64 + 397 = 14757 [X]. Terms:
- 13,829: the simple lifts of round 7, c a unit (FINDINGS 232, checked twice).
- 419 + 48 = 467: round-7 scale zero (c -> 0): groups 110, 80, 12, two cubics (419) and the n_1 = n_2 = 0 group (48)
  (FINDINGS 232; the 12-branch part exactly in FINDINGS 246).
- 64: the 32 origin branches of round 8 at k = 0 (v(c) = -2, v(tau) = 2; FINDINGS 237, 246).
- 397: Section 1.2.

The twice-checked accounting of `cgpt/order14-24/README.md` (13,829 + 691 zero-scale + 237 infinite-scale) is the same
set of places: 691 = 467 + 224 and 237 = 88 + 85 + 64 [D, X].

Disjointness [P, X, M]:
- the 13,829 have c a unit; all other places have c = 0 or infinity;
- c -> 0: the 467 lie over the bases of round 7 and the 224 over k = 1, k = infinity and q = 6k^2-15k+10 = 0.
  `code/zero_scale_bases.py` (log `logs/zero_scale_bases.log`): the degree-110 and degree-80 base polynomials of round 7
  (`bb/round7/boundary.json`, monic, ascending) have h(1) != 0 and gcd(h, q) = 1 modulo 1,000,003 [M], so their
  Hensel lifts (finite k, k = k0 mod p) avoid k = 1, infinity and the roots of q [P]; the sextic, the two cubics and
  (2k-1)(3k^2-3k-1) avoid them over Q [X];
- c -> infinity: the 88 lie over the round-7 centres (k* a root of 6k^2-7k-6, 22k^3-23k^2-11k-13, 18k^2-17k-17, or
  k* = 5/3, 3/2), the 85 and the origin group over k = 0, 2; at k = 0, X = 0 the team tree (round10_b `zero.log`) puts
  the origin group under its own first edge 1/1d16m6 (96 sheets) next to zero1-zero7 (78 sheets; 96 + 78 = 174, the
  multiplicity of X = 0 in the fibre);
- inside the Newton groups the places are distinct leaves of exact Puiseux trees (team logs: "sheets accounted").

Double counting: the 88 appear in round 7 as arcs and in round 10 as Newton groups (b1, g1, bX2, p354, p361, p452, p461);
the simplified count takes them once, as Newton groups, and takes from round 7 only the 13,829 and the 467. Correct.

Generic nonvanishing of tau [P]: any place with a finite order of tau shows that tau is not identically zero on the
geometric component through it (for example the 13,829 simple zeros, or any exact team order above); since C is
irreducible over Q (FINDINGS 237) and tau is defined over Q, Galois conjugation carries this to every geometric
component. h is not identically zero by the same kind of evidence (finite team orders of h). So "the earlier generic
witness or a nonzero local evaluation suffices" is correct.

Independence and its limits: we did not recompute any Puiseux tree or Laurent series ourselves. Recomputing v(tau)
needs the whole source reconstruction over number fields of degree up to 32 (hours per group in the earlier checks);
three exact team computations of these groups already exist (FINDINGS 237, 240, 246). Our part is an own tally of those
stored data, own matching to the round-7 and round-8 lists, and the base-disjointness test.

## 2. Claim 2: direct invertibility of H [P, X]

### 2.1 The argument written out (before reading ChatGPT's wording in detail)

Hypotheses (README Section 9, checked twice): U, U' are two-dimensional subspaces of V_6; mutual moments
B(a, d) = B(ta, d) = B(Ja, d) = 0 for a in U, d in U'; U has a basis of node eigenvectors a_i with D_{lam_i} a_i in U,
and likewise U' with nodes mu_j; the annihilator identity U = Ann_{V_6}(U' + JU') and U' = Ann_{V_6}(U + JU); two
monomials t^(m-1), t^m (2 <= m <= 6) never both lie in U or in U'.

(a) Identities (all checked symbolically for generic a, g in V_6, `code/pairing_identities.py`, log
`logs/pairing_identities.log`) [X]: B is symmetric; B(a', g) = B(a, g'); B(Ja, g) = B(a, Jg); B(K', g) = kappa g'(0)
with kappa = 1/56; B(ta, g) = B(a, (1-t) g);
 B(D_lam a, g) = B(ta', g) - lam H(a, g),  B(a, D_mu g) = B(a, tg') - mu H(a, g),
 B(D_lam a, g) + B(a, D_mu g) + B(a, g) = (1 - lam - mu) H(a, g) + kappa a'(0) g'(0),
 B(ta', g) = B(a', g) - B(a, tg') - B(a, g),  B(ta', Jg) = B(a, (1-t)g - Jg).
Negative control: with the unreflected pairing int f g dt the last five identities fail.

(b) Bilinear form of the four-entry identity. For eigenvectors a (node lam) of U and d (node mu) of U', the mutual moments
give B(D_lam a, d) = B(a, D_mu d) = B(a, d) = 0, so (1 - lam - mu) H(a, d) = -kappa a'(0) d'(0). With H(La, d) = lam H(a, d)
and H(a, L'd) = mu H(a, d), this reads H(a, d) - H(La, d) - H(a, L'd) = -kappa a'(0) d'(0); both sides are bilinear, so
it holds for all a in U, d in U'. Likewise B(a, tg') = H(a, L'g) for all a in U, g in U' (from B(a, D_mu d) = 0).

(c) Suppose H is singular. Take a != 0 in U with H(a, .) = 0 on U' and d != 0 in U' with H(., d) = 0 on U. In (b) the
left side vanishes, so kappa a'(0) d'(0) = 0, and kappa != 0. Since B is symmetric and B(a', d) = B(a, d'),
H(a, d) = H~(d, a), where H~ is the same pairing with the ends exchanged; all hypotheses are symmetric in the ends. So
we may assume a'(0) = 0.

(d) a' has degree <= 5 and a'(0) = 0, so a' is in V_5, inside V_6. For g in U': B(a', g) = H(a, g) + kappa a'(0) g'(0) = 0
and B(a', Jg) = B(Ja', g) = B(a, g) = 0 (a(0) = 0). By the annihilator identity a' is in U. Also B(a, tg') = H(a, L'g) = 0.
By (a): B(ta', g) = B(a', g) - B(a, tg') - B(a, g) = 0, and B(ta', Jg) = B(a, (1-t)g) - B(a, Jg) = B(ta, g) - B(Ja, g) = 0
(mutual moments). ta' has degree <= 6 and vanishes at 0, so ta' is in V_6, and by the annihilator identity ta' is in U.

(e) a and a' are nonzero (a(0) = 0, a != 0 makes a nonconstant) and independent (different degrees), so U = <a, a'>.
Let m = ord_0 a; a'(0) = 0 gives m >= 2, and m <= 6. Write ta' = alpha a + beta a'. The coefficient of t^(m-1) is
-beta m a_m on the right and 0 on the left, so beta = 0 (characteristic 0); then (j - alpha) a_j = 0 for all j, so a is a
monomial t^m (checked for m = 2..6 in the script). Then U = <t^(m-1), t^m>, which the consecutive-monomial lemma of
Section 9 forbids. Hence H is invertible.

### 2.2 Comparison with ChatGPT's text
Every step of the simplification is correct, with the definitions above: the four-entry identity in bilinear form,
"by reflection suppose a'(0) = 0" (justified by symmetry of B and of H, (c)), a' in U, B(a, tg') = H(a, L'g) = 0, the
two displayed identities (both [X]), ta' in U = <a, a'>, beta = 0, a monomial, contradiction. Two remarks:
- "the last equality uses the mutual moments": precisely B(a, (1-t)g) = B(ta, g) = 0 and B(a, Jg) = B(Ja, g) = 0.
- "a' in V_6 annihilates U' and JU'": the JU' part uses a(0) = 0 (B(a', Jg) = B(a, g)), not a'(0) = 0.

### 2.3 What it replaces, and what it does not
In README Section 9 the invertibility of H was proved by (i) "All four of the endpoint derivatives in this last matrix are
nonzero" (annihilator identity + monomial lemma, using spectral disjointness 1 - lam - mu != 0), then (ii) the Cauchy-type
determinant: in node bases H = diag(a_i'(0)) [-kappa/(1 - lam_i - mu_j)] diag(d_j'(0)) with determinant proportional to
(lam_1 - lam_2)(mu_1 - mu_2) / prod(1 - lam_i - mu_j), which needs all four derivatives nonzero, distinct nodes at each
end and disjoint spectra. The direct proof replaces (ii) and the use of (i), of distinct nodes and of disjoint spectra
for this purpose; it still uses the annihilator identity and the consecutive-monomial lemma, as (i) did. The reconstruction
L = T H^(-1) needs only invertibility (T(a, d) = H(La, d) is linear). The nonzero-derivative lemma (i) is still the source
of h, H != 0 in the two-end formulas z = F/H, w = (E - F)/H of Section 9; the simplification rightly says to retain it
wherever such guards are used.

Earlier checks of the replaced text: README Section 9 was checked twice, `realization/checks/o14_casesplit_a/CHECK.md`
items 9.5-9.7 (four-entry formula, endpoint derivatives, Cauchy determinant) and `o14_casesplit_b/CHECK.md` item 21
(cited as "README Sections 1-9 (checked twice)" in FINDINGS 231); the algebra (four-entry formula, Cauchy determinant)
again symbolically in FINDINGS 236 (`o14_bb_inputs_a`, `_b`), where the stage-column steps (disjoint spectra, nonzero
endpoint derivatives, annihilator identity) were quoted.

## 3. Claim 3: organization

### 3(a) Branch 1 without the degree-5418 projection
README Section 8 uses H(b) = Res_c(P21, R) (degree exactly 5418) to prove that the admissible shape set is finite and to
bound the remaining equation in b by 2608 (after 2810 degrees at b = 9..12), giving at most 26,080 candidate pairs. The
branch-1 certificate (`realization/one_more/order14_24_branches/NOTES.md`; FINDINGS 208) concludes from
e(b)^2 m^6 in I' = <W, D, E, R1> and m != 0 at admissible points that e(b) = 0, then excludes the seven orbits. That
logic does not use the finiteness statement, the 2810 or the 2608 [P]. **But** the certificate needs <Gr> inside I'
(e^2 m^6 in <Gr> and I' in <Gr> are [X] in `o14_branch1_a`; the reverse inclusion is "step (1)"). Step (1) has two
proofs: Singular's std over Q (29.4 h) with a Hilbert-function argument (FINDINGS 208; the computation itself never
recomputed independently, INVENTORY Q23), and the properness argument of FINDINGS 245, checked a second time in FINDINGS
249. The second one uses u_b = det Syl_c(W, r; 21, 228), r = Res_Y(D, R1) — the same degree-5418 resultant
(`o14_qi_E/NOTES.md` lines 35, 80-86, 135: "5418 is README Sec. 8's degree of H(b)") — through its membership in the
ideal, the weight bound deg u_b <= 5418 and its nonzero top coefficient modulo p. So:
- the README's projection paragraph (finiteness, 2810, 2608, 26,080) can be dropped [P];
- the resultant itself cannot be dropped from a twice-checked proof: either keep u_b (degree bound and top coefficient)
  inside the proof of dim Q[x]/I' <= 510 (FINDINGS 245, 249), or rest step (1) on Singular over Q, which is not
  checked twice. The finite-shape exclusions (43 orbits, the quartic component) stay needed for m != 0 and F(c) != 0,
  as the simplification says.

### 3(b) A2: independent columns imply w(1-w) != 0
Proof [P] (README Section 6, last paragraph, checked twice by `o14_casesplit_a`, `_b`): in A2 the four columns
(t-w)f, t(t-w)f, (t-w)Jf, J^2f lie in T_7(13), of dimension 17 - 13 = 4, which contains K. If they are independent they
span it, so K is a combination of them. At w = 0 all four are divisible by t^2 (f(0) = 0, Jf has order >= 2), while
K'(0) = 1; contradiction. So w != 0; at the right end the node is 1 - w, so w != 1. Thus every admissible A2 pair with
independent central columns has w(1-w) != 0. In `cgpt/order14-24/quartic-certificate.md` the section "The endpoint fibres
of the actual ideal" serves only to exclude w = 1 (and w = 0 by reflection) from the eleven-generator ideal, which makes
the statement "unit ideal" true but is not needed for the theorem: the norm argument for w != 0, 1 ("The norm
polynomial", "All common nodes on the residual curve") does not use it. The endpoint multiplicities that (a), (b) of
FINDINGS 215 need (the 19-row Puiseux table at w = 0, 1 for the regular norms) and the endpoint divisions w^30 (w-1)^20
of the hyperplane determinants belong to the shared central-curve and norm construction, not to this section. Claim
correct. (FINDINGS 233 checked the endpoint fibres too; that check becomes surplus, not wrong.)

### 3(c) Gamma reduction order and the shorter d_4 = 4 case (`o14_qi_A_a`, FINDINGS 241)
- Order of steps [P, read]: `o14_qi_A_a/CHECK.md` Section 2 (Phase 1 at each end with its own data only: d_4 = 4 gives
  z = 10, alpha/beta give z = 10, gamma gives special q impossible or P4 with z = 11, using dim U_7(s) = 17 - s - [z > s],
  which holds for any opposite end, and faithfulness at the same end; Phase 2 then uses z' <= 11 from the other end).
  We followed each dependency: no step of Phase 1 uses the other end. This is the repair of
  `order14_lower_closed/CHECK.md` item 14 (LC), so the order is supported by two checks (LC, o14_qi_A_a) [P, Q].
- Shorter d_4 = 4 route (`o14_qi_A_a/NOTES.md` 2.4-2.5, avoiding N1 Lemma 4 and N2 Proposition 2): we recomputed its
  algebraic sub-claims with own code (`code/d4_four_checks.py`, log `logs/d4_four_checks.log`) [X]: v0 = Jq =
  t^2(t-1)^2(2t-1)/2; dim(V + JV + tV) = 5 exactly when y(y-1) != 0; A2: the four columns have rank 4 for every w and
  lie in t^2 P, so K is not in their span; A1: rank <= 3 iff {c_12, c_13} = {0, 1} (Groebner basis {a + b - 1, b^2 - b});
  M_6(11) = Ann<v0, tv0, Jv0> = <ev_1, f'(1), f'(0)>; after the exchange U = <Jv0, (t-1)v0>, dim(U + tU + JU) = 4 with
  annihilator <f'(0), f'(1), f''(1)> in V_7, and K'(0) = 1 forces a row of M_7(12) with nonzero f''(1) coefficient;
  N((t-1)f) = 2 ga f'(1) + be f(1) - de f'(0); and the moment equations j = 2, 3, 4 give q = -60(1-u) != 0. The
  generalization of E Section 6 from f''(1) + n' f'(0) to ga f''(1) + be f'(1) + de f'(0) (ga != 0) is correct: only
  ga != 0 and pi(kappa) in <pi(r_8)> are used in step (iii) [P]. Not re-derived here: the type-B part of 2.5 (two nodes:
  (s, p) in {(2,1), (1,0)}; one node: change of basis to type A).
- Comparison with `o14_qi_A_b`: that check covers only N3 Lemmas 1-2 (test B) and quotes Q1 (gamma reduction); it does
  not treat the step order or d_4 = 4 (Q5) at all. So the shorter d_4 = 4 route had one check (o14_qi_A_a's own
  derivation, LC having checked the longer route through N1 Lemma 4, N2 Proposition 2 and E Section 6); this check adds a
  second, partial one (type A cases and the final contradiction; type B not redone).

## Reproduction

From this folder: `python3 code/tally_zeros.py ../../..`, `python3 code/zero_scale_bases.py
../../../cgpt/order14-24/bb/round7/boundary.json`, `python3 code/pairing_identities.py`, `python3 code/d4_four_checks.py`
(sympy; each under a minute on the laptop, well under 1 GB). Outputs are in `logs/`.

## Open

- Claim 1: no own recomputation of the Puiseux trees or of v(tau) (Section 1.3); the three groups q1, q6, z have only
  modular team values (not needed for the count).
- Claim 3(c): the type-B part of the d_4 = 4 route not re-derived.
