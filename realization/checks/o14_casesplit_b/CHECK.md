# Check B of the case split in `cgpt/order14-24/README.md` (order 14, 24 stages, linear problems)

Date: 2026-12-12. Checker B (AI agent), independent of checker A (`../o14_casesplit_a/`, not read). Not peer reviewed,
not formalized. Second check of README Sections 1-5 (first check: `../order14_24_a/CHECK.md`, older README version);
independent check of Sections 6-10, with the focus on the **reduction**: does every 24-stage explicit tableau of linear
order 14 fall into one of the cases listed in Section 10, and are the statements of Sections 1-9 that lead there correct?

**Version checked:** `cgpt/order14-24/README.md`, 561 lines, file time 2026-12-12 17:30:31,
SHA-256 `f46d4e9e2acc3077c527d7c6abe6cef72167c0a876e119225cb9d563b3c44d44`.

Labels: [P] re-derived by hand; [X] own exact computation (over Q, or modulo a prime together with a stated lifting or
reduction argument that gives the statement over Q); [M] modulo a prime only; [N] own numerical computation;
[Q] quoted, status given. No program of ChatGPT was run or imported; all programs here are my own (`NOTES.md`).

## 1. Verdict

1. **The case tree of Sections 1-9 is complete.** I rebuilt it from the arguments (Section 2 below). Every 24-stage
   tableau falls into exactly one of: A-B; A1 with central nodes {0,1}; A1 with exactly one endpoint (branch 1); A1 with
   no endpoint (branch 2); A2 with dependent central columns at one end; A2 with independent columns at both ends;
   B-B with one of the ten unordered pairs of opening states. I found no missing case. The inputs quoted from earlier
   notes (minimality, the cut count, d_4 = 3, the exclusion of gamma openings, the opening classification) are listed in
   Section 4 below.
2. **No error found** in the statements of Sections 1-9 that lead to Section 10. My independent computations agree with
   every claim I tested (table in Section 3): the Section 1 constants and cut formulas, the four mixed-pair
   certificates of Section 4 (by Groebner bases modulo a new prime, a different algorithm from the README and from
   check A), the dependent-A2 table and its ten orbits, the exclusion of all ten orbits by the openings (at new primes,
   with my own implementation of the eight tests), the five rational shapes of Section 7, the exclusion of the central
   pair {0,1}, and (by hand) the boundary lemmas of Section 9.
3. **Correction to the status table at the top of the README (completeness of the list, not of the proof):** the table
   "Case up to reflection" omits three B-B pairs, **I-alpha/I-alpha, I-alpha/I-beta and I-alpha/II-alpha**. Section 10,
   item 4 mentions them as excluded by "earlier closed systems" [Q]. The source is
   `realization/one_more/order14_proof7/NOTES.md`, Sections 1 and 2b (status [C0-p]: closed multiprojective systems
   empty in all charts modulo one prime P = 1073741789, passage to characteristic 0 by the reduction principle of
   `order14_proof6/NOTES.md` Section 3). That note says these computations "have not been checked by a second person",
   and that the norm step for I-alpha/I-beta and I-alpha/II-alpha "has no second method". **So three of the ten B-B
   pairs rest on a single unchecked computation in an older model of the B-B block.** I did not recheck them. The table
   also does not list the two cases closed inside Sections 6 and 8 (A2 with dependent columns; A1 with nodes {0,1});
   these are proved in the README and checked here.
4. **Sub-reductions inside branches that nobody has checked yet** (as far as the records show): (a) inside A2, the
   reduction of every A2 end with independent columns to the regular or common-quartic component of ordinary
   II-beta F2 (`interior/README.md`, `interior/end_checks/README.md`: 19 of 20 one-end charts excluded); FINDINGS 215
   quotes it. (b) inside branch 1, README Section 8 apart from the remaining component: valuation two, F4, the other
   F2 states, the quartic component and the 43 finite-shape orbits (`../o14_branch1_b/CHECK.md` line 180 says "not
   independently checked"). I checked the central pair {0,1} of Section 8 only. (c) Branch 2 (the 20 charts of
   `interior/`) is under check elsewhere (`../o14_branch2_a/`, no CHECK.md yet).
5. **Overall status of order 14 with 24 stages (unchanged):** open. The reduction is complete, but the B-B pair
   II-beta/II-beta is open in the README itself, five B-B pairs are excluded conditionally on the fibre counts of round
   six, three I-alpha B-B pairs rest on the unchecked [C0-p] computation of item 3, and the sub-reductions of item 4
   are unchecked.

## 2. The case tree (my reconstruction) and where each case is closed

Notation as in the README: x in T_5(11) the left tail column (x_12 != 0), y the right tail row, Z = A^2 - CA + AC,
nodes c_i, central block = stages 12, 13 (A-A) or the six stages 10-15 (B-B).

| # | case | why the split is exhaustive | closed by | checked |
|---|---|---|---|---|
| 0 | a 24-stage method gives a minimal generalized tableau with 24 stages, h = 0, (d_5,d_6,d_7) = (5,7,9) at both ends | cut count, minimality | [Q] short_proofs, order12 NOTES | `order14_24_a` items 1, 3 |
| 1 | each end: d_4 = 3, opening I-alpha, I-beta, II-alpha or II-beta | d_4 = 4 and gamma excluded | [Q] proof5, part 2, order14_enum | `order14_lower_closed` items 13-16, 19 (P4 family: [M] at two primes plus a reduction argument) |
| 2 | each end type A (dim T_5(11) = 1) or B (T_5(11) = 0) | dim T_5(9) = 2, T_5(12) = 0, drop <= 1 per stage [P] | - | here [P]; controls [N] |
| 3 | A-B (any states; A end on the left by reflection) | - | Sections 2-4 (A-end parameters eliminated, all four B states) | A; here: Sections 2-3 [P], certificates [X] by a new route |
| 4 | A-A: Zx = 0 at stage 13 gives (c_13 - c_12) a_{13,12} = 0 [P] | three subcases | | |
| 4a | edge 0 and c_12 = c_13 | impossible: dim T_6(13) = 1 forces a monomial [P] | Section 6 | here [P] |
| 4b | A1: edge 0, c_12 != c_13; nodes {0,1} | | Section 8, first part | here [X] (ideal membership over Q[b,c]) |
| 4c | A1, exactly one node in {0,1} (by reflection 0) | | branch 1 (FINDINGS 208) | remaining component twice; README Sec. 8 internal steps not independently checked (item 4b of the verdict) |
| 4d | A1, neither node in {0,1} | | branch 2 (`interior/`) | under check elsewhere |
| 4e | A2: edge != 0, c_12 = c_13 = w; columns (3) dependent at some end | shape lemma [P, X]; ten orbits [X] | Section 6 | here [X] at new primes |
| 4f | A2, columns (3) independent at both ends | then w != 0, 1, dim Q_2 = 6 (Section 7) | 20 one-end charts (`interior/end_checks`), then round 4 (FINDINGS 215) | chart reduction unchecked (item 4a of the verdict); round 4 checked |
| 5 | B-B: Sections 5 and 9 (four distinct bridge nodes, boundary lemmas, reconstruction from the two stage-nine rows) | | | Section 5: A; Section 9: here [P] |
| 5a | I-alpha with I-alpha, I-beta, II-alpha | | [Q] proof7 Sections 1, 2b, [C0-p] | **none** (item 3 of the verdict) |
| 5b | I-alpha / II-beta | | round 5 (FINDINGS 213) | twice |
| 5c | I-beta/I-beta, I-beta/II-alpha, I-beta/II-beta, II-alpha/II-alpha, II-alpha/II-beta | | round 6, conditional on exact fibre counts | `cgpt_o14_round6_a`, `_b` |
| 5d | II-beta / II-beta | | open | - |

Ten unordered B-B pairs = 3 (5a) + 1 (5b) + 5 (5c) + 1 (5d). The A-A subcases 4b-4f partition A1 and A2. Thus every
case of Section 10 appears, and every leaf of the tree is a case of Section 10 or is closed inside Sections 6 and 8.

Within the subcases the README uses the following exhaustive dichotomies, all re-derived by hand: F2 / F4 at an A end
(either a_{11,10} h_10 = 0 for every h in U_5(9), which gives Jh in S_f, or c_10 = c_11 and (t - G)h in S_f; Section 7);
the valuation m in {1, 2} of an A quintic (width lemma, Section 7); the A1 central exchange (Section 6).

## 3. Items tested

| item | README place | label | result | how (file) |
|---|---|---|---|---|
| 1 | Sec. 1: B(t^i,t^j) = i!j!/(i+j+1)!; K; K'(0) = K(1) = 1; six constraints of rank 6; shifted Legendre P_7 nonzero at 0, 1; J^2 = tJ - Jt; formula (1) | X | correct | `s1_basic.py` |
| 2 | Sec. 1 cut formulas dim T_7(s), dim T_6(s); pivots of E_7, E_6 | P, N | correct | re-derived; [N] control on the 19-stage order-12 tableau (analog with 14, 11, 19) and two 25-stage order-14 tableaux, both ends, every cut: 0 failures (`s1_cuts.py`, logs `s1_cuts_*.log`) |
| 3 | Sec. 1: A/B classification; type-A f not a monomial | P | correct | dims 2 -> 0 between s = 9 and 12, drop <= 1 per stage; [N]: the right ends of the 25-stage tableaux have T_5 profile 2, 1, 1, 0 (type A) |
| 4 | Sec. 2: Z = 0 on 12-15; A_0^2 = [C_0,A_0] = 0; J^2 f gives the stage-nine functional; node pattern; relation (2) | P | correct | re-read; agrees with A |
| 5 | Sec. 3: the four state systems (I-alpha Hankel minors; I-beta recurrence, gcd(L(P),L(D)) = 1; table identities of degrees 3, 4 at physical scale; II-alpha; II-beta integrated equation = 120 N(J^2 q); II: a = Jq(k)/Jq(1)) | X | correct | `s1_basic.py`, `s4_mixed.py`; II-beta generators vanish at 6 random rational physical points, negative control nonzero |
| 6 | Sec. 4: no projective zero of the A-B systems over any field of characteristic 0 | X | correct | **new route**: reduced Groebner bases modulo 1000003 (msolve F4). I-alpha, I-beta, II-alpha: no standard monomial in degrees 5, 9, 9, i.e. full column rank of the integer Macaulay matrix mod p, hence over Q (`s4_msolve.py`). II-beta: all ten affine charts of P^4 x P^1 empty modulo 1000003, hence no zero in characteristic 0 by reduction of a projective zero at a prime above p (`s4_iib_charts.py`). Positive controls (coefficient row t^7 of (2) dropped): standard monomials remain up to degree 20 (30, 120, 120), II-beta v = 1 charts nonempty |
| 7 | Sec. 5 | P | correct | re-read; agrees with A (not recomputed) |
| 8 | Sec. 6: (c_13 - c_12) a_{13,12} = 0; A1/A2 split; A1 masses | P | correct | re-derived |
| 9 | Sec. 6: dependent shapes (m,n); D = (n-m)(n+2); recurrence; zero-node two-term shape | P, X | correct | dependence solved directly in sympy for all ten (m,n) and compared with the README recurrence (`s6_a2dep.py`) |
| 10 | Sec. 6 table of gcd degrees (5, 10, 15, 5, 10, 5; empty; zero node: r = -165, -165, -110; four "all" cases) | X | correct, identical | `s6_a2dep.py`, log `s6_a2dep.log` |
| 11 | Sec. 6: rank 4 of the eight rows at every factor; rank 5 with the coupling row except w = 1 in (1,5); in the "all" cases the coupling row lies in the row space | X | correct | exact divisibility of all 4x4 and 5x5 minors by each irreducible factor (`s6_a2dep.py`) |
| 12 | Sec. 6: ten orbits, degrees 1, 4, 10, 12, 5, 10, 5 and three rational | X | correct (total 50) | `s6_a2dep.py` |
| 13 | Sec. 6: each orbit fails all eight opening tests at one end | X | correct | own implementation of the eight tests (rank minors via the quotient by S_v, F2/F4, F2 pairing, II stage-seven equation), nodes as points of P^1 with fixed multidegrees, emptiness of every chart over F_p-bar by msolve, at **new primes** 3001-3023 (README: 1009, 1013), with rank 4/5 and rank of v, tv, Jv checked at the place (`s6_openings.py`). The README's excluded end fails all eight at every orbit; at (1,5) both ends fail. The other end passes several tests (nonempty), which shows the tests can see zeros |
| 14 | Sec. 6: independent columns at both ends imply w != 0, 1 and the form of K | P | correct | re-derived |
| 15 | Sec. 7: deg f = 5 for type A; F2/F4 dichotomy | P | correct | re-derived |
| 16 | Sec. 7: width lemma (supports {m,m+1,m+2} impossible), hence m in {1,2} | P, X | correct | hand argument checked; [X] generic-coefficient rank test for m = 1, 2, 3 (`s8_01.py`) |
| 17 | Sec. 7: dim Q_2(f) = 6 when the four central columns are independent | X | correct | own derivation of the recurrence from the dependence; case f = t + v t^5: gcd of minors v^2; otherwise exact resultant (gamma + 1)^15 after removing a common factor that divides f_5; exactly five solutions = the README shapes d = 7..11 (`s7_q2.py`) |
| 18 | Sec. 7 partner kernels: A1 supports {1}, {1,2}, {2,3}, {3,4}, {4,5}; A2 supports {1},...,{5}; gcd of the other 4x4 minors = power of (w - 1) | X | correct | `s7_q2.py` |
| 19 | Sec. 8: shape t(t-k)f = (a + bt)Jf + dJ^2f, a = -k(m+1), d = 7(6-b) | P, X | correct | solved in sympy (`s8_01.py`) |
| 20 | Sec. 8: central pair {0,1} impossible | X | correct | T = m_1(m_0 - m_1) reduces to 0 modulo a Groebner basis over Q of the six middle moments in Q[b,c], for (1,1), (1,2), (2,2); positive control: the README's zeros (1,9), (0,10), (1,10) of the six moments (`s8_01.py`) |
| 21 | Sec. 9: boundary lemma a_{16,15} != 0, c_16 != y; M_11 = 0; M_21 != 0, c_16 not in {y,z}; plane <f, D_z f>; scalar identity; nine of twelve mutual equations suffice; z = F/H, w = (E-F)/H; four-entry formula; endpoint derivatives nonzero; reconstruction by L = T H^{-1}; one-end parametrization; trace test | P, X | correct | read line by line and re-derived (details in `NOTES.md`); [X] for the identities kappa = 1/56, B(K',g) = B(tK',g) = kappa g'(0), J D_z f = (t-z)f - Jf + z f'(0) K, the Cauchy determinant, invertibility of i!j!/(i+j+2)!, first row of the inverse pairing (`s1_basic.py`) |
| 22 | Sec. 10: list of cases | P | complete as a list in Section 10; the top table omits three B-B pairs (verdict item 3) | Section 2 above |

## 4. Quoted inputs on which the reduction rests (not rechecked here)

| input | source | status |
|---|---|---|
| minimality, separation, end, reflection lemmas; lower bound 24 for generalized tableaux | `writeup/proof/short_proofs.tex` | checked earlier (see `../order14_24_a/CHECK.md` Section 4) |
| h != 0 gives 25 stages | `realization/order12/NOTES.md` Sec. 2 | checked (`../order12/`) |
| d_4 = 4 impossible; no gamma opening; opening classification and pivots | proof5, part 2, order14_enum, `../order16_end/CHECK.md` Sec. 3 | checked in `../order14_lower_closed/`; the P4 family of gamma ends rests on [M] computations at two primes plus a reduction argument |
| B-B: I-alpha against I-alpha, I-beta, II-alpha | `one_more/order14_proof7/NOTES.md` Secs. 1, 2b ([C0-p]) | **not checked by anyone** |
| stage-nine functionals ("Levels"), the distinguished opening quintic h | `one_more/order14_proof/NOTES.md` Sec. 4, proof5 Sec. 3 | used as quoted in my opening tests |

## 5. Not checked

- The per-branch and per-pair exclusions themselves (branches 1, 2, A2 charts and round 4, B-B rounds 3-6): outside this
  check by assignment.
- README Section 8 beyond the central pair {0,1} (P_m, the finite shape tests, the 43 orbits, the quartic component,
  the degree-(21,21) component and the degree-5418 polynomial).
- Sections 10.2 and 10.3 (the one-end charts of `interior/`).
- The README's own logs and its 80 opening certificates: I did not rerun them; I recomputed the ten orbit exclusions at
  other primes with my own code.
- Section 5 computations (bridge formula): read only; check A of `order14_24_a` reproduced them.
- The three I-alpha B-B pairs (Section 4 above).

## 6. Recommendations

1. Add the three I-alpha B-B pairs to the top table of the README with their real status ([C0-p], one unchecked
   computation in the older model), and either have them checked or redo them in the framework of Section 9 and
   `bb/README.md` (the I-alpha source curve of round 5 with the opposite I-alpha, I-beta, II-alpha tests).
2. Have the A2 chart reduction (`interior/end_checks`) and the internal steps of README Section 8 checked; both are
   on the path from the case split to "excluded" for A2 and branch 1.
3. Add rows "A2, dependent central columns (ten orbits)" and "A1, central nodes {0,1}" to the top table, with their
   sections, so that the table is a complete list of leaves.
