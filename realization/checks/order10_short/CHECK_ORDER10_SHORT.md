# Independent check of `realization/order10_short/PROOF.md` (Cat(10,14) is empty in characteristic 0)

Date: 2026-12-07. File checked: md5 e9fe654833baf17f6e907d18212151de. Notation as there. Labels: [P] re-derived by hand; [X] computed exactly over Q; [F] exact over a finite field; [M] exact modulo a large prime; [N] high-precision numerical.

## Verdict

**The proof is correct. I found no gap and no wrong step.** One printed formula is off by a factor 2 that has no effect (correction 1). The other corrections add reasons that are omitted.

**The theorem is false in characteristics 13, 73, 463 and 1231 [F].** The files `tableau_F*.txt` are explicit 14-stage tableaux with c = A1 over these prime fields that satisfy all conditions for words of length <= 9 (1023 words, i.e. the 512 conditions and their copies under A1 = C1).
Over F_251, F_563 and F_73369 there are 14-stage data in the sense of Section 0 (with eta_12 = eta_13 = 0). Together they realize **every branch of the case distinction**: Case 1(i), Case 1(ii), Case 2, Case 3 and its reflection.
All statements of Steps 1-3 and relations (3), (4), (5) hold on all seven and on their reflections; only the final arithmetic of each case fails. So Steps 1-3 have been tested at 14 stages itself, and each of the final contradictions needs arithmetic that is specific to characteristic 0.

This is a check by hand and by exact computation, not a formal verification.

## 1. Step table

| Step | Status | How checked, remarks |
|---|---|---|
| 1, minimality | correct [P] | Restrict to the span of the columns first; then the quotient still has eta_1 != 0, because the columns span it. b_s != 0 since (bw)_s is a multiple of b_s |
| 1, growth (a), (b), (c) | correct [P] | j = 1 included (the quadratic defect lies in F_2 = F_1 then). (b): (1-t)^2 = 2J*(1-t), and bY eta = 1/2 |
| 1, separation through 5 | correct [P] | lengths 5+4 = 9; q in P_4 against t^0..t^4 |
| 1, dim F_5 >= 5 | correct [P] | Lemmas 2-4 of `order9` use only: words span, A eta = C eta, (0,P) in S_3 implies P = 0, and dim F_j = j-1 for j <= 4. None uses the order or the number 12. I re-derived all three; correction 2 |
| 1, count, reflection | correct [P],[F] | lengths 4+5 = 9. The reflection has b'A' = b'(I-C') because A eta = C eta, and is again of minimal size. Dimensions 0,1,2,3,5 on both sides in all seven finite-field data |
| (2) | correct [P],[F],[N] | om in P_4 against t^1..t^5 (4+5 = 9) |
| 2, polynomials of x and v | correct [P],[X],[F] | correction 3 (degree < 3) |
| 3, Claim: dimension <= 1 | correct [P] | two independent elements on stages 8..14 have a nonzero combination on 9..14, against (2). Independence of th^2 and (th^2)'(t-e) for c != 0: Groebner basis [X] |
| 3, Claim: "exactly one" | correct [P],[F] | not both: the entries a_76 x_6 and (c_7-c_6)x_7 are not both 0. At least one: commutator. All four combinations occur over finite fields |
| 3, commutator | correct [P],[X] | 4+2+3 = 9; only (i,j) = (7,6) contributes |
| 3, v A^3 x | correct [P],[F],[N] | 3+3+3 = 9; stages 6 < 7 < 8 < 9 is the only path; value -E |
| (3) and reflection | correct [P],[X],[F] | 5+4 = 9. det(th', t th', th) = -c^2. Holds with V from (P') or (Z') |
| (4) | correct [P],[X],[F] | 4+2+3 = 9 |
| 4, quintics, (5) | correct [P],[X] | |
| 4(i) | correct [P],[X] | M orthogonal to P_3, pi_4, r_1^2 r_2^2 = 1/21. d is a square in Q(sqrt 7) iff d or 7d is a square in Q; 21 and 147 are not. Degree 8; orbits of r_i + 3r_j have sizes 4, 4, 8. Both subcases: tau fixes c, c' if b = -a (then c' = -c) and exchanges them otherwise (then {c,c'} = {-a,-b}). E is a rational polynomial in c, c', so tau(E) = E(tau c, tau c') > 0 |
| 4(ii) | correct [P],[X] | three equations, N, E, (A), (B), (C), r, U, the cubic, all bounds on [0.15,0.16]; correction 1. Extension of the embedding: m, a_1, b_1 are algebraic over Q(q) |
| 5 | correct [P],[X] | |
| 6, determinant, F | correct [P],[X] | F = positive constant times a Gram determinant |
| 6, irreducibility | correct [P],[X] | coefficient valuations (constant term first): at 7: 1,1,1,0,0,0,0; at 3: 2,1,1,1,0,0,0. The valuations of the zeros are as stated; v(w) must be an integer, which leaves 0 at 7 and 0 or 1+0 at 3. sympy also finds F irreducible |
| 6, contradiction modulo 7 | correct [P],[X] | 100800E is used as an integer polynomial, so the factor 7 in 100800 does no harm; correction 4 |
| Part II, "sum of (4) follows from (3)" (Part IV) | correct [P] | take f = th in (3) and f = si in its reflection, and integrate by parts |
| Part II, c != A1 | consistent with the table in `order11/PROOF.md`, which I read but did not check | |

## 2. The final systems, derived from the supports [X]

`systems.py` does not use the text of Steps 4-6. It starts from v (stages 1..9) and x (stages 6..14), applies A and C, tracks the first or last stage (with the two-stage jump where C is diagonal on an equal pair), and writes <weight * polynomial> = 0 for every pair of disjoint supports with total length <= 9.
With c != 0 and c' != 1 inverted, the Groebner basis over Q is [1] in all four cases: (P)(P') 9 equations, (P)(Z') 6, (Z)(P') 6, (Z)(Z') 3. Total time 8 s (sympy).

`algebra.py` verifies every formula of Steps 2-6 from the definitions. It was written before I read `check_proof.py`. I then reran `check_proof.py` and `test_data.py`; the output is identical to the stored logs.

## 3. Primes, and data over finite fields [F]

Primes p > 10 at which a final system is solvable over an algebraic closure (`primes.py`; p <= 10 is excluded because 10! must be invertible):

| Case | Quantity | Primes > 10 | Constructed |
|---|---|---|---|
| 1(i), b = 1-a | norm of (b-a)N - 2E | 37, 563, 73369 | data over F_563, F_73369 |
| 1(i), c = 1-a | same | 4793 | no (nodes not in F_4793) |
| 1(i), c' = 1-a | same | 251 (and 43, but there c = 1+c', so it belongs to 1(ii)) | datum over F_251 |
| 1(ii), m = 0 | 4/3 - 49/25 = -47/75 | 47 | not attempted (c = 1, c' = 0 coincide with c_14, c_1) |
| 1(ii), m != 0 | resultant of (6) and the cubic | 13, 43, 73, 5591 | tableau over F_73 |
| 2 | 1456 = 2^4 * 7 * 13 | 13 | tableau over F_13 |
| 3 | resultant | 17, 41, 463, 1231 | tableaux over F_463, F_1231 |

(The prime 139 divides the resultant in 1(ii), but the full system is the unit ideal there. At every other prime in the table that I tested with a Groebner basis modulo p, the full system is solvable; the output is in `logs/primes.log`.)

*Construction* (`construct.py`). Row r of the dual basis has last stage r and a length lev(r); it acts on E_{9-lev} through the polynomial only. The weights are those predicted by the proof: 1, 1-t, (1-t)^2, two combinations, (si^2)', then the rows of Steps 2, 3 at stages 8, 7, 6, and evaluation at c, integral over [0,c], etc. at stages 5..1.
A and C are obtained row by row from small linear systems. Where the proof says that equal nodes are adjacent, the entry of C between them is required to be 0; C is then diagonalizable by a triangular change of basis. The systems are consistent exactly because the final equations hold modulo p.
`verify.py` is stand-alone and checks each file from the definition. All files violate order 11.

In the three data of Case 1(i), eta_12 = eta_13 = b_2 = b_3 = 0. This is forced when c_2, c_3, c_12, c_13 are different from each other and from the other nodes [P]: the quadrature formula with weights b_i eta_i has at most ten different nodes and is exact to degree 9, so it is the Lobatto formula and b_i eta_i = 0 at these four stages;
Lemma 2 for r = 2 gives eta_2 != 0, hence b_2 = 0, and b_13 != 0 by reflection, hence eta_13 = 0. (For stages 3 and 12 I only observed it.) I did not look for tableaux (eta = 1) in this case with further equal nodes.

## 4. Soundness on existing data (`steps.py`)

- **Relaxed solutions** (NOTES, Section 8; C triangular with Jordan blocks) [N]: Steps 1-3 hold, including dimensions 0,1,2,3,5 on both sides, (2), the polynomials, 15 pairings, V_0, v A^3 x = -E, c_6 = c_7 and c_8 = c_9. The first statement that fails is that X vanishes at stage 7 and V at stage 8: the entries are C_76 x_6 and v_9 C_98, not 0. (5) fails too. This is exactly the first use of diagonal C at stages 6..9.
- **Zhang (11,17)** [N]: dimensions 0,1,2,3,5 on both sides; (2) on both sides; polynomials of x and v; all 31 pairings with |w| <= 4. Here c_6 = c_7 and a_76 != 0 on the left, and a_{12,11} = 0 and c_11 != c_12 on the right. So alternatives of both types occur in a real method (at 17 stages the Claim itself does not apply).
- **Stepanov (10,15)** [M]: dim F_1..F_5 = 0,1,2,4,6 and dim F'_1..F'_5 = 0,1,2,3,5. On the second side c_11 = c_12, the polynomial, v_10 != 0, c_9 = c_10 and a_{10,9} != 0 hold, as PROOF.md says.

## 5. Corrections (exact replacement text)

1. **Step 4(ii).** "(C)-(A) is (3-7q)r + 2qU + q+1 = 0." -> "Half of (C)-(A) is (3-7q)r + 2qU + q+1 = 0." (The difference is twice this expression. The next sentence is right for the printed equation.)
2. **Step 1, "dim F_5 >= 5".** After "so Lemmas 2-4 of `order9` apply" add: "(they are stated for 12 stages, but their proofs use only that the words span, that (0,P) in S_3 implies P = 0, and that dim F_j = j-1 for j <= 4)".
3. **Step 2.** "Since int_0^c t(t-c)(t-e) dt = c^3(2e-c)/12, after scaling it is" -> "So its integral from 0 to t has degree <= 4 and double zeros at 0 and c, and after scaling the polynomial is". (As printed, degree 2 is not excluded; it would be t(t-c), with integral -c^3/6 != 0.)
4. **Step 6.** "since F is irreducible we may embed Q(e,p,a) in an algebraic closure of Q_7 so that e is this zero." -> "since F is irreducible we may embed Q(e) in Q_7 so that e is this zero. The determinant of the first two equations is prime to 7 there (see below), so r and s are in Q(e), and p and a are algebraic over Q(e); extend the embedding to Q(e,p,a)."
5. **Step 1, minimality.** "restrict to the span of the columns, or pass to the quotient by" -> "restrict to the span of the columns, and then pass to the quotient by". (In this order eta_1 != 0 is clear for the quotient.)
6. **Step 4(i).** After "because neither 21 nor 21*7 is a square in Q" add "(a rational number d is a square in L only if d or 7d is a square in Q)".
7. **Part II, new remark.** "**Characteristic 0 is needed.** There are 14-stage tableaux satisfying all conditions over the fields with 13, 73, 463 and 1231 elements (`checks/order10_short/tableau_F*.txt`), in Cases 2, 1(ii), 3 and 3. In Case 1(i) there are 14-stage data over F_251, F_563 and F_73369."
8. **Header.** Status: replace "Not yet checked by a second person or agent." by "Checked independently (`realization/checks/order10_short/CHECK_ORDER10_SHORT.md`: correct)."

## 6. Files and commands (run in this directory; everything together takes under a minute on one core)

| File | Content | Command |
|---|---|---|
| `algebra.py` | every formula, exact over Q | `python3 algebra.py` |
| `systems.py` | the four final systems from the supports | `python3 systems.py` |
| `primes.py` | primes and F_p-points of the final systems | `python3 primes.py` |
| `construct.py` | tableaux and data over finite fields | `python3 construct.py` |
| `verify.py` | stand-alone check of the seven files | `python3 verify.py` |
| `steps.py` | Steps 1-3, (3)-(5) on all data and methods | `python3 -B steps.py` |

Logs are in `logs/`. `steps.py` takes field classes and elimination from `../order9/own.py`, readers from `../lib.py`, and the relaxed solutions from `../../cat10_theory/relaxed_module.py`. The workstation was not used.

**Not checked:** `block.py` was not rerun (its modular result is not used in the proof); the remark on c != A1.
One run of an early version of `construct.py` was stopped at its 115 s limit, over the team's guideline of one minute.
