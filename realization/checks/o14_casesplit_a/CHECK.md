# Check A of the case split in `cgpt/order14-24/README.md` (order 14, 24 stages, linear problems): the reduction

Date: 2026-12-12. One independent checker (AI agent, checker A); not peer reviewed, not formalized. A second checker
(B) works independently; no coordination.
**Version checked:** `cgpt/order14-24/README.md`, 561 lines, file time 2026-12-12 17:30, SHA-256 prefix
`f46d4e9e2acc3077` (SHA-256 of the copy rerun on the workstation: `src_manifest.sha256` in the workstation folder `rk_chk_o14cs_a`).
**Scope:** the reduction, i.e. that every 24-stage generalized tableau of linear order 14 falls into one of the cases
of Section 10, and the case-level statements of Sections 6-9 used to get there; the changes in Sections 1-5 since the
check `../order14_24_a/CHECK.md`; the list of quoted inputs. Not in scope: the exclusions of the individual cases
(branch 1: FINDINGS 208; A2: FINDINGS 215; B-B pairs: FINDINGS 213, 229; branch 2: separate checkers).
Labels: [P] re-derived by hand; [X] own exact computation; [M] own computation modulo a prime; [R] the author's
program rerun on a copy, output compared with the archived log; [Q] quoted, with its status.

## 1. Verdict

**Sections 6-9 are correct as a reduction, with one small correction (Section 7) and no gap that affects a
conclusion.** The case list of Section 10 is complete up to reflection, given the quoted inputs, **except that three
of its ten B-B state pairs (I-alpha/I-alpha, I-alpha/I-beta, I-alpha/II-alpha) are excluded in the project only by
closed systems that are empty modulo one prime, not checked by anyone** (Section 4 below), and that the A2 step
"both ends lie on the regular or common-quartic component of ordinary II-beta F2" (Section 10.3, `interior/`) is
not part of Sections 6-9 and, as far as I can find, has not been checked by anyone (FINDINGS 215 quotes it).
The author's Section 1-9 programs, rerun on a copy, reproduce the archived log line for line (§6).

**The changed parts of Sections 1-5 are correct.** The checked 541-line version is not kept anywhere (not in git;
no copy on the laptop or the workstation); the earliest later copy (556 lines, 2026-12-09 22:14, on the workstation)
has Sections 1-9 identical to the current file. I identified the changes from the quotations and repair suggestions
in `../order14_24_a/CHECK.md` and checked each (Section 5 below).

Corrections and remarks (none changes a conclusion):

1. **Section 7, "In fact their first five coefficient rows are invertible."** The determinant of the first five
   coefficient rows of F, JF, t^2F, tJF, J^2F is -(r+1)/5760 [X], so the statement fails at r = -1. There F_3 = 0
   (F = t + t^2), which the preceding sentence already excludes ("all five coefficients must be nonzero"), and the
   program discards it as a vanishing top coefficient. Suggested wording: "invertible for r != -1; r = -1 gives F_3 = 0".
2. **Section 10, item 4 and the table at the top:** "[Q] Earlier closed systems exclude I-alpha paired with I-alpha,
   I-beta or II-alpha." The source (`realization/one_more/order14_proof7/NOTES.md`, Sections 1 and 2b, located via
   the Section 11 list) labels these [C0-p] ("closed system empty modulo one prime") and states that the
   computations have not been checked by a second person; `bb/README.md` in turn refers back to the parent README for
   them. These three pairs are therefore not excluded over characteristic 0 in the project. The top table of the
   README does not list them at all. A cheap route to an exact exclusion seems available: round 5
   (`round5.md`, FINDINGS 213) shows that every admissible I-alpha source point surviving the reflected trace lies in
   one Galois orbit of 422 points, and neither the source curve nor the trace depends on the opposite opening; testing
   that orbit at the same degree-one place against the I-alpha, I-beta and II-alpha opening tests (as was done for
   II-beta) would close all three pairs over characteristic 0, if they fail [H].
3. **Top table status lines are older than the project record:** the rows "conditional on 2,823 / 2,755 accepted
   exact fibres" are now verified (FINDINGS 229, 3,876 and 3,806 fibres); only ordinary II-beta/II-beta is open
   among the pairs the table lists.
4. **Section 6, redundancy (not an error):** the three dependent A2 orbits with n < 5, (1,3) and (2,4) and (1,4),
   are already impossible by the first paragraph of Section 7 (every type-A quintic has degree exactly 5); the
   opening certificates for them are not needed.
5. **Section 8, silent integer parameter:** the finite-orbit step adds b = i for -5 <= i <= 2 to the shape factors;
   b = -2 gives no orbit because P_1(-2,k) = const (k-1)^10 [X] (only the excluded node k = 1); the program skips it
   without printing. The integer boundary values printed by the opposite-row step (b in {-3,...,1} and 9,...,12) are
   all either F_5 = 0 (9,...,12) or in the tested list.
6. **Section 1, "the characteristic-zero treatment of gamma":** the quoted exclusion of the gamma family P4 is
   [M] at two primes plus a reduction argument (`../order14_lower_closed/CHECK.md` item 16, as already noted by
   `../order14_24_a`). The README's wording is stronger than the project's check status for this input.

## 2. Completeness of the case split (Section 10 and the table at the top)

Every row is a necessary alternative; "exhausts" means the alternatives listed at that level cover all cases.

| level | alternatives | why exhaustive | where treated | status of this step |
|---|---|---|---|---|
| end type | A (T_5(11) a line), B (T_5(11) = 0) | dim T_5(9) = 2, T_5(12) = 0, drop of at most one per stage | §1 | [Q, P] checked in `order14_24_a` |
| pair of types, up to reflection | A-B, A-A, B-B | | | |
| A-B | excluded | | §§2-4 | checked in `order14_24_a` (certificates reproduced there) |
| A-A center (stages 12, 13) | (edge 0, nodes distinct) = A1; (edge != 0, nodes equal) = A2 | (c_13-c_12) a_13,12 = 0 from Z x = 0; (edge 0, nodes equal) gives (t-w)f ∝ Jf in T_6(13) of dim 1, so f is a monomial | §6 ¶1 | [P] |
| A1, endpoint status | no central node in {0,1}; exactly one (reflect to node 0); nodes {0,1} | left columns Jf, tJf, J^2f, Gf dependent iff a node is 0 (right: iff a node is 1); l != k | §6 ¶3 | [P] |
| A1, nodes {0,1} | excluded | ideal identity with the mass product T | §8 | [X] own Groebner bases (`sec8_curve.py`): 1 lies in <six moments, uT-1> for valuation pairs (1,1), (1,2), (2,2); [R] |
| A1, valuations | m = 1, 2 only | exponents within m..m+2 impossible; deg f = 5 | §7 ¶1-2 | [P] |
| A1, one endpoint | branch 1 | | §8; FINDINGS 208 | see §3 below |
| A1, no endpoint | branch 2 | rank six at both ends (§7) | §10.2, `interior/` | separate checkers |
| A2, dependence | dependent at some end (includes w = 0 or 1); independent at both ends | | §6 | [P] |
| A2 dependent | ten orbits, four "all" cases, factor w-1 of (1,5) | relation types (w != 0: unique shape per (m,n); w = 0: f = t^m + r t^n) | §6 | [P]; table [X] own (`sec6_gcd.py`); 80 opening certificates [R] |
| A2 independent | rank six at both ends, w != 0, 1 | | §6 end, §7 | [P] |
| A2 independent, opening charts | 20 one-end charts (10 opening charts x 2 flags) per end; 19 excluded, both ends ordinary II-beta F2 on the regular or common-quartic component | | `interior/README.md`, `interior/end_checks/README.md` | **not in Sections 6-9; not checked** (quoted in FINDINGS 215) |
| A2, II-beta F2 components | quartic/quartic, quartic/regular, regular/regular | | round 3, round 4 | FINDINGS 215 |
| flags at an A end | genuine F2 (a_11,10 != 0 and some member nonzero at 10) or F4 | definition; at a rank-six end F4 forces a_11,10 = 0 | §6, §7 | [P] |
| B-B | double node with chain plus simple node on each block, four distinct bridge nodes; boundary restriction | | §5, §9 | §5 checked in `order14_24_a`; §9 [P] here |
| B-B state pairs | 10 unordered pairs of {I-alpha, I-beta, II-alpha, II-beta} | states: [Q] gamma and d_4 = 4 excluded | §10 item 4 | 3 I-alpha pairs: **[C0-p] only, unchecked** (correction 2); I-alpha/II-beta: FINDINGS 213; five pairs: FINDINGS 229; ordinary II-beta/II-beta: open; exceptional II-beta charts: in the B-B checks |

I found no case that is dropped silently at the level of Sections 6-9: degenerate nodes (w = 0, 1; k = 0, 1; zero
nodes in either B spectrum), rank drops (Q_2(f) of rank five; four central columns dependent; H singular; the
four-row kernel), endpoint coincidences (central node equal to G in F2; c_16 = y or z) and the chart restrictions
(units of k, w, c; opening II with k != 0, 1) are each either excluded by a stated argument or sent to a finite test.
Within branch 1, the left-end analysis (state x flag x valuation) is exhaustive: m = 1 F4 (V = <F, tF'>), m = 1
genuine F2 (four states), m = 2 (I-alpha impossible; I-beta and II-alpha with V inside or not inside t^2 P; II-beta
F2 impossible, II-beta F4 with a_11,10 != 0 or = 0). The opposite end has rank six, so its flag is F4 with
a'_11,10 = 0 or genuine F2; all four opposite states in F4 and three in F2 are excluded, leaving opposite genuine F2
II-beta, which is handled jointly with the left analysis: finite shapes (43 orbits, all excluded) or the (21,21)
component (FINDINGS 208).

## 3. Sections 6-9, item by item

| item | README place | label | verdict | how |
|---|---|---|---|---|
| 6.1 | A1 / A2 dichotomy | P | correct | Z_13,12 = -(c_13-c_12)a_13,12 (A^2 has no path 12 -> 13); dim T_6(13) = 1 |
| 6.2 | A1 exchange of 12, 13; both tail entries nonzero at both ends; m_0m_2 - m_1^2 = RS(l-k)^2; A2: B(Jf,g) = y_13 a_13,12 x_12, w = B(tJf,g)/B(Jf,g) | P | correct | T_5(11), T'_5(11) unchanged by the exchange; T_5(12) = 0 holds for the exchanged tableau |
| 6.3 | A1: Jf, tJf, J^2f, Gf in U_7(13) (dim 4, contains K); dependent iff lk = 0; K = eGf + (a+bt)Jf + dJ^2f, e = 1/(lk), f_1 f_5 != 0 | P | correct | lowest terms; coefficient 429 = f_5(e + b/6 + d/42) |
| 6.4 | A2: columns (3) vanish through 13, dependent if f_1 = 0 | P | correct | |
| 6.5 | dependent shapes: (t-w)(tf-(m+1)Jf) = D J^2 f, D = (n-m)(n+2), recurrence; w = 0: f = t^m + r t^n | P, X | correct | re-derived; `sec6_gcd.py` checks the relation for all ten (m,n) |
| 6.6 | eight tests vanish on the block; total length <= 13 | P | correct | |
| 6.7 | gcd table (degrees 5, 10, 15, 5, 10, 5; r = -165, -165, -110; four "all"; four "empty") | X | correct | own code: same degrees; factors (1,3): 1+4; (1,4): 10; (1,5): (w-1)^3 and 12; zero node as stated; `logs/sec6_gcd.log` |
| 6.8 | rank 4 of the eight rows over each factor; adjoining B(Jf,t^j) gives rank 5 except w = 1 in (1,5); "all" cases have B(Jf,g) = 0 | P, X | correct | own ranks over Q[w]/(h); "all" cases by hand (t f, t^2 f, tJf span t^(m+1..m+3) for r != 0) and generic rank 4 with the coupling row [X] |
| 6.9 | ten orbits, total degree 50 | X | correct | 1+4+10+12+5+10+5+3 |
| 6.10 | S_v = U_6(11); N of R_6(9) kills v, tv, Jv, h, th, Jh (and J^2 q in beta); F4 / F2 dichotomy; F2 extra pairing; divided stage-seven equation is a polynomial | P | correct | (Zx)_11 = -(c_11-c_10)a_11,10 x_10; supports of J^2 h (from 12) and the opposite column (through 11) disjoint, lengths 7+6 |
| 6.11 | lifting argument and prescribed degrees for the 80 certificates | P, R | correct as an argument; certificates [R] | see §6 |
| 6.12 | independent at both ends => K = (a+bt)(t-w)f + d(t-w)Jf + eJ^2f, a = -1/w, coefficient formula | P | correct | expanded by hand |
| 7.1 | deg f = 5 for every type-A quintic; genuine F2 / F4 | P | correct | deg h = 5 in all four states |
| 7.2 | width: exponents within m..m+2 impossible (A1); m in {1,2} | P | correct | three levels of moments; uses the six A1 moments t^a J^d f, a+d <= 3, d >= 1 |
| 7.3 | independence => dim Q_2(f) = 6: case beta = 0 gives f = t + v t^5, gcd v^2 | P, X | correct | own: gcd of six-row minors v^2 (`sec7_rank.py`) |
| 7.4 | case beta != 0: recurrence, all F_i nonzero, scaling | P | correct, **wording (correction 1)** | det of the first five rows is -(r+1)/5760 |
| 7.5 | the shapes r = 1/d, x = -1/(2d), 7 <= d <= 11, and the f table | X | correct | own Groebner basis: last element (r-1)(r+1)^2(2r-1)(2r+1)(7r-1)...(11r-1); r = 1, 1/2: x = 0; r = -1, -1/2: F_5 = 0; f values agree |
| 7.6 | partner kernels: A1 exponents {1}, {1,2}, {2,3}, {3,4}, {4,5}; A2 monomial t^(d-6) for w != 1 | X | correct | own: same supports; A2 4-row minor gcds 1, (w-1), (w-1)^2, (w-1)^2, (w-1)^2 |
| 7.7 | at a rank-six end some member of V is nonzero at 10; F4 there forces a_11,10 = 0 | P | correct | J((t-G)h) = (t-G)Jh - J^2 h gives a dependence in Q_2(f) with coefficients b, a-Gb, -Ga |
| 8.1 | endpoint relation, a = -k(m+1), d = 7(6-b), recurrence | P, X | correct | own derivation; `sec8_curve.py` |
| 8.2 | {0,1} excluded | X | correct | own Groebner (see table above) |
| 8.3 | P_m: total degree and degree in k 10 (m=1), 5 (m=2), integer leading coefficient | X | correct | own: leading coefficients 37102665600 and 240240 |
| 8.4 | shape tests; F4 with m = 1 gives V = <F, tF'>; I-alpha impossible there | P | correct | h(0) = 0 forces the f' coefficient to vanish |
| 8.5 | two-root elimination for II-beta | P | correct | |
| 8.6 | genuine F2: G differs from both central nodes, G != 0; m = 2 gives V in t^2 P | P | correct | e_11 is a common invariant line outside W (W meets {x_10 = 0} only in the line of e_12) |
| 8.7 | valuation two, all states and flags (five bullets) | P, Q, X | correct | quoted state rows match `order14_proof/NOTES.md` §4 "Levels" (N_9 = sN_7 + zs, M_5(9) = <N_7, θN_7, N_9>); I-beta gcd x^2(x-1)^2 [X] own (`sec8_ib_val2.py`, with n_2 = 1, n_3..6 = 0 at x = 0 and n_j ∝ j(j-1) at x = 1); II-alpha span argument re-derived; II-beta tF' not in S_F and V = <F,(t-1)F'> re-derived |
| 8.8 | opposite stage-nine row: N = B(J^2f,.) in F4 (a'_11,10 = 0), N = B((t-z)Jf,.) in genuine F2; rank condition <= 3 | P | correct | adjointness B(Jf,g) = B(f,Jg) |
| 8.9a | opposite end in F4, states I-alpha, I-beta, II-alpha: the resultants with P_m leave only integer b | X | correct | own code (`sec8_ia_f4.py`, `sec8_beta_f4.py`; Section 3 identities with a positive control on both parametrizations): gcds in b, m = 1: b^4 (b+1)^8 (b+2)^14 (b+3)^3 (b-9)^18 ... for I-beta and II-alpha, (b+1)^4 (b+2)^10 (b+3)^2 (b-9)^12 ... for I-alpha; m = 2 likewise; **identical to the factor lists in `checks.log`**. Also opposite genuine F2, I-alpha, m = 2 (`sec8_ia_f2.py`: z removed by 2x2 minors, c by the fourth rank row B(J^4 f, t^2(t-c)^2) = 0, k against P_2): the first minor alone keeps a degree-39 factor, the gcd of the three is b^2 (b+1)^2 (b+2)^6 (b-10)^18 (b-11)^12 (b-12)^6, as in the log; m = 1 (workstation): integer factors only, see §6 |
| 8.9b | integer b sent to the finite-orbit test | X | correct | own factorization of P_m(b0,k), -5 <= b0 <= 2 (`sec8_bint.py`): b0 = -2 leaves only k in {0,1} for m = 1, 2; the other orbit degrees (m=1: 10,10,5,2,4,6,8; m=2: 5,5,5,1,2,3,4) equal those in the log |
| 8.9c | II-beta F4 opposite, F2 opposite eliminations, F2 valuation-one eliminations at the endpoint end, quartic component, 43 orbits | R | rerun, see §6 | logic of each elimination reviewed at the level of necessity (every equation used is a consequence of the stated identities); the elimination code itself not rewritten |
| 8.10 | resultant degree bound d r + e p - p r <= d e | P | correct | equals de - (d-p)(e-r) |
| 8.11 | finite system at one endpoint (degree 5418 etc.) | - | not needed for the reduction | branch 1 is closed by FINDINGS 208 |
| 9.1 | a_16,15 != 0 and c_16 != y (chain argument) | P | correct | ZW = 0 (Ê_5 has rank 9 on the last nine coordinates), M_11 = 0 at stage 15; ZAW = 0 if (y-c_16)a_16,15 = 0 (Ê_4 rank 8, T'_4(8) = 0 [Q]) |
| 9.2 | M_21 != 0, c_16 not in {y, z}, (y-z)(W_z)_15 = M_21 (AW_y)_15 | P | correct | |
| 9.3 | f determined by N; plane <f, u>; P ∝ Jf | P | correct | v_2 = -z f'(0) from the linear term |
| 9.4 | twelve mutual moments, nine suffice; J D_z f identity | P, X | correct | own symbolic check (`sec9_ident.py`) |
| 9.5 | κ = 1/56; F = zH, E - F = wH; (1-z-w)H = -h; four-entry formula; B(tK',g) = κ g'(0) | P, X | correct | own symbolic check |
| 9.6 | U = Ann(U' + JU'); all four endpoint derivatives nonzero; two monomials impossible | P | correct | first nonzero entry of v: c_i = 0 and v_i = c_i x_i |
| 9.7 | Cauchy determinant; L = T H^(-1) recovers nodes and planes | P, X | correct | own: det = (l1-l2)(m1-m2)/Π(l_i+m_j-1) |
| 9.8 | one-end parametrization; opposite scalar identity, trace equation | P | correct | B = 0 is the integrated double-line identity; tr(L'T') = μ_simple tr(T') |
| 9.9 | parameter count ("four continuous parameters") | P | correct as a count | finiteness itself is in `bb/` (B-B checks) |

## 4. Quoted inputs of the whole reduction and their status

| input | used in | source | status in the project |
|---|---|---|---|
| minimal generalized tableau, separation, end, reflection, pairing, growth, cut inequalities, lower bound 24 | §1 | `writeup/proof/short_proofs.tex` | checked (see `../order14_24_a/CHECK.md` §4) |
| h != 0 => dim F̂_5 >= 6 | §1 | `realization/order12/NOTES.md` §2 | checked (`../order12/CHECK_ORDER12.md`) |
| openings I, II, functionals F, Piv F_6, F_7, faithfulness of R_5(9), dim U_5(9) = 2; alpha/beta stage identities (N(Jh) ∝ F(h); N((t-x)h) ∝ F(h), N(J^2q) = 0) | §§1, 3, 6-9 | `order14_proof/NOTES.md` §4; `../order16_end/CHECK.md` §3 | checked (`order16_end` is itself a check with proofs; `order14_24_a` items 4, 20) |
| state rows on V: M_5(9) = <N_7, θN_7, N_9> (alpha), N_9' - x N_9 = p N_7 (beta) | §8 valuation two | `order14_proof/NOTES.md` §4 "Levels" | **read here, matches; not separately checked elsewhere as far as I found** |
| U_5(12) = 0 | §1 | [N1] Theorem 1 | checked (`../order14_lower_closed/CHECK.md` item 17) |
| no gamma end | §1 | `order14_proof5` §§4-6 | checked with a repair (items 13, 14); family Gb [X]+[M] (item 15); **family P4 [M] at two primes** (item 16) |
| d_4 = 4 impossible | §1 | [N1] Lemma 1, [N2] §6a, [E] §6 | checked (item 19) |
| minimality observation (K) for a C-eigenrow killing A; faithfulness of R_4(8), R_5(8), R_5(9) | §8 | `order14_proof5` §3, `short_proofs.tex` | checked within `order14_lower_closed` / `order16_end` (not re-read in full here) |
| T'_4(8) = 0 in a non-gamma opening | §9 | opening classification | follows from Piv F_4 and d_4 = 3 [Q], as in `order16_end` §3 |
| B-B I-alpha/I-alpha, I-alpha/I-beta, I-alpha/II-alpha excluded | §10 | `order14_proof7` §§1, 2b | **[C0-p], unchecked** |
| B-B I-alpha/II-beta excluded | §10 | `round5.md` | FINDINGS 213, checked twice |
| B-B I-beta/I-beta, I-beta/II-alpha, I-beta/II-beta, II-alpha/II-alpha, II-alpha/II-beta excluded | §10 | `bb/round6/` | FINDINGS 229, checked twice |
| B-B finiteness of all pairs; exceptional charts; ordinary II-beta/II-beta | §10 | `bb/README.md`, `first-pivot-proof.md`, round 3/4 | partly quoted by FINDINGS 213/229 as unchecked; ordinary II-beta/II-beta open |
| branch 1 excluded | §10 | `realization/one_more/order14_24_branches/NOTES.md` | FINDINGS 208, checked twice; it quotes §§6-10 except what its check B re-derived, and ChatGPT's 43 finite-shape orbit exclusions: these are covered here (§3, §6 of this file) |
| branch 2 excluded | §10.2 | `interior/`, `last_pair/` | separate checkers (in progress) |
| A2: reduction to ordinary II-beta F2 components (19 of 20 one-end charts) | §10.3 | `interior/README.md`, `interior/end_checks/README.md` | **unchecked** (FINDINGS 215 quotes it) |
| A2: three II-beta F2 combinations excluded | §10.3 | round 3/4, `quartic-certificate.md` | FINDINGS 215 (two of three checked twice, quartic/quartic once) |

## 5. Sections 1-5: changes since the checked version

The checked version is not available; Sections 1-9 are identical in the 2026-12-09 22:14 copy and the current file
(own `diff`). The current text differs from what `../order14_24_a/CHECK.md` quotes in these places; each was checked:

| place | change | verdict |
|---|---|---|
| header | table of case status; notation paragraph (letters a,b,c,d reused) | the notation paragraph answers minor issue (iv); table: see corrections 2, 3 |
| §1 ¶2 | "use the characteristic-zero treatment of gamma and d_4 = 4. The prime enumeration is unnecessary" | gamma family P4 is [M] in the project (correction 6) |
| §1 ¶3 | T_6(s) formula now with the explicit argument (Ann(E_6) ⊂ Ê_7 = Ann(F_6), dimension 10; any representative weight is a multiple of the degree-7 shifted Legendre polynomial; endpoint value times b_24) | [P] correct; answers minor issue (iii) of `order14_24_a` |
| §1 ¶6 | "a polynomial identity is promoted to a column identity only when the difference vanishes through the last pivot of its defect space" | [P] correct |
| §2 ¶4 | third node at stage 15 gives (Ax)_15 = 0 since [C_0, A_0] = 0 | [P] correct; the half-sentence `order14_24_a` asked for |
| §3 | "No ratios of these moments are used"; "Necessity suffices"; II-beta "include all exceptional linear recurrences, u = 0, D = 0, every repeated node" | [P] correct (all equations are polynomial consequences without division) |
| §4 | the sentence "In particular f_1 != 0 and the physical chart has v = 1" is gone; zero-kernel wording; I-beta planted control now reports the unaltered rank 655 of 715 at 29 | correct; answers minor issues (i), (ii) |
| §5 | "a change of basis within a consecutive block"; "permits a zero node in either spectrum"; rational control with a zero node | [P] correct; control [R] |

## 6. Reruns (author's programs on a copy)

**[R] All Section 1-9 programs reproduce the archived log.** `code/rerun_toplevel.sh` ran `check.py` through
`ii_shape.py` (the top-level part of `run_all.sh`; not `interior/`, round 4 or round 5, which belong to the case
checks) on a copy on the workstation, one core, memory cap 16 GB. Output `logs/rerun_toplevel.out` (810 lines) is
identical to lines 1-810 of `cgpt/order14-24/checks.log` except three lines naming the stored 25-stage tableaux, which
were renamed in the repository cleanup (`s25_p14_medium.txt` is now `s25_p14_realization_medium.txt`, etc.).
Total 249 s, largest peak resident memory 349 MiB (`mixed_beta.py`); per-script figures in `logs/rerun_toplevel.err`;
SHA-256 of the sources run in `logs/src_manifest.sha256`. A first attempt stopped at `boundary_pencil.py` because the
workstation's SymPy 1.12 lacks `Matrix.to_DM`; the rerun used SymPy 1.14 (the laptop's version) in a private virtual
environment. This covers in particular the 80 Section 6 opening certificates, the 43 finite-orbit exclusions of
Section 8, the II-beta opposite eliminations, the F2 valuation-one eliminations and the quartic component. A rerun
shows that the programs do what the log says; the review of what they compute is in §3.

Independent reproductions of logged results by own code (all agree with `checks.log`): the Section 6 table
and orbit degrees; the Section 7 shape resultant factors and partner kernels (log lines 287-293); the {0,1} pair
(log lines 294-299: rational zeros (1,9), (0,10), (1,10) without uT-1, consistent with my lex bases); the opposite
F4 factor lists for I-alpha, I-beta, II-alpha at m = 1, 2 and the I-alpha F2 list at m = 2 (log lines 300-375), all
identical; the I-alpha F2 elimination at m = 1 (workstation, 99 s, 195 MiB, `logs/sec8_ia_f2_m1.log`): gcd
b^5 (b+1)^10 (b+2)^26 (b+3)^6 (b-9)^36 (b-10)^36 (b-11)^24 (b-12)^6, only integer factors as in the log (the log's
pairing of equations differs, so the multiplicity of b differs: 8 there); the I-beta valuation-two gcd (line 378);
the integer orbit degrees (lines 539-593, 673-727).

## 7. Not done

- I did not rewrite the author's elimination code for the II-beta opposite eliminations, the F2 valuation-one
  eliminations at the endpoint end, the quartic component, the 43 orbits or the 80 Section 6 certificates; these are
  [R] reruns plus a review of the necessity of each equation.
- The A2 one-end chart exclusions (`interior/end_checks/`) and the three I-alpha B-B pairs are outside Sections 6-9;
  I only established their status.
- The degree-5418 finite system of Section 8 (not needed: branch 1 is FINDINGS 208).

## 8. Files and reproduction

| file | what | time, peak memory |
|---|---|---|
| `code/polyops.py` | own polynomial helpers (pairing, J, t) | |
| `code/sec6_gcd.py` | §6 shapes, gcd table, coupling ranks, "all" cases, zero-node roots | 13 s, laptop |
| `code/sec7_rank.py` | §7 binomial case, five-row determinant, Groebner basis of the augmented minors, five shapes, partner kernels | 7 s, laptop |
| `code/sec8_curve.py` | §8 endpoint relation, P_m, {0,1} pair | 55 s, laptop |
| `code/sec8_bint.py` | P_m(b0,k) at integer b0, -5 <= b0 <= 2 | 20 s, laptop |
| `code/sec8_ia_f4.py M`, `code/sec8_beta_f4.py M {Ib,IIa}`, `code/sec8_ia_f2.py M` | opposite-state eliminations (F4: I-alpha, I-beta, II-alpha; F2: I-alpha) | 14-44 s, up to 0.24 GB, laptop; `sec8_ia_f2.py 1` on the workstation (99 s, 195 MiB) |
| `code/sec8_ib_val2.py` | §8 I-beta valuation-two gcd | 1 s |
| `code/sec9_ident.py` | §9 identities | 2 s |
| `code/rerun_toplevel.sh` | reruns the top-level part of `run_all.sh` (Sections 1-9 programs) script by script with time and memory | workstation |
| `logs/` | outputs of all of the above | |

Run the own scripts from `code/` with `python3 -u <script>` (SymPy). The rerun: copy `cgpt/order14-24` (without
`interior/`, `bb/`) to `<root>/cgpt/order14-24` with `realization/one_more/order12/` and the three
`search/solutions/s25_p14_realization_{medium,minerr,smallcoef}.txt` beside it, make FLINT 3 visible to
pkg-config, and run `sh code/rerun_toplevel.sh <root>/cgpt/order14-24`.
