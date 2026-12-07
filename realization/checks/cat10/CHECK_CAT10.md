# Independent check of "Cat(10,14) is empty over every field of characteristic 0"

Date: 2026-12-07. Object: `realization/cat10_theory/NOTES.md` (Theorem 1) and its scripts. Notation as there.
Labels: [P] proved or re-proved here by hand; [X] computed exactly in characteristic 0; [F] exhaustive over a finite field
(evidence in characteristic 0, not proof); [M] exact method reduced modulo a 61-bit prime; [N] numerical, 60-95 digits.

## Verdict

**Theorem 1 is correct, after expository fixes. I found no mathematical gap and no wrong step.** Every hand step was re-derived, and
every case of Section 6 was redone with my own code, in characteristic 0 and without the author's auxiliary polynomials.

The fixes (Section 8 below) do not change the argument. The one that must be made before this is presented as a complete proof is
fix 1: Lemma 1 is needed for data (eta with zero entries; invariant subspaces; quotients), while the cited .tex proves it only for tableaux.
The proof does carry over; it is written out in Section 2 below. Two explanatory remarks in NOTES Section 7 are inaccurate (fixes 4, 5).

What this check is not: it is not a formal verification. Section 6 relies on Singular 4.4.1, FLINT and sympy. All parts of it were
done by at least two computations (mine and the author's), but mostly with the same two libraries.

## 1. Step table

| Step (NOTES) | Status | How checked |
|---|---|---|
| Lemma 1 (surplus) for data | correct; proof must be written out (fix 1) | [P] Section 2; [F] `closure_eta.c`, F_7, F_11, F_13 |
| Lemma 2 (prefix) for data | correct | [P] Section 2; [F] asserted at every prefix in `openings.c` |
| b_14 != 0, irreducibility, separation through 5 | correct | [P] |
| 2.1 h_1 = 0, dim F_5 = 5, dim V_3 = 3 | correct | [P] V_3 E_5 = 0 since 3+5+2 = 10 |
| 2.2 reflection, identity (1), separation of the reflection | correct | [P]; [M],[N] `steps.py` |
| 2.3 flag-adapted eigenbasis, dim F_4 = dim F'_4 = 3 | correct; one sentence missing (fix 2) | [P] Section 3 |
| 2.4 N = 0 | correct | [P] Section 3 |
| 2.5, 2.6 (not used) | identities for P, Q, R correct | [X] sympy; dimension 2k-10 by hand |
| Section 3 (dim R_j(r) = r-j, moments) | correct | [P] |
| Lemma 3 | correct; normalization wording (fix 3) | [P] by support patterns, Section 4; [F] `openings.c` |
| Lemma 4 | correct; all of G1-G5 occur over Q | [P]; [F]; [X] `sparse_examples.py` |
| Section 5: v, x, om != 0, g != 0, budgets, om in X, g in G | correct | [P] Section 5; [M],[N] `steps.py` |
| Lemma 5 | correct, including v_7 = 0, c_7 = c_6, c_7 equal to any other node | [P] Section 5 |
| 6(a) 16 monomial pairs | correct | [X] own code |
| 6(b) G1 with X2..X5 and reflections | correct | [X] 80 ideals, Singular over Q; 40 again in sympy over Q |
| 6(c) (I)x(II'), (II)x(I'), (II)x(II') | correct | [X] Singular over Q, plus resultants for (II)x(II') |
| 6(d) (I)x(I') | correct | [X] own elimination over Z, Singular over Q for the special points |
| Section 8 (relaxed solutions) | confirmed | [N] two solutions, all 512 conditions |
| Consequences | correct, for tableaux with c = A1 (fix 6) | [P] + `verify_stepanov15.py` rerun |

## 2. Lemmas 1 and 2 for a datum (A, C, eta) [P]

Hypotheses: A strictly lower triangular, C diagonal, A eta = C eta, eta_1 != 0, irreducible; for Lemma 1 also separated through 5.
No entry of eta after the first is assumed nonzero. Below, "m_k(u)" = u C^k eta, and F_k = span{w eta - w^1(C) eta : |w| <= k}.

**Growth.** F_1 = 0. Let d = A C eta - C^2 eta/2 in F_2. If d = 0, then z = C eta is supported where c != 0 and z = 2 C^+ A z (C^+ inverts the nonzero
entries), so z = 0 by nilpotence, and (0,t) is in S_1: not separated. (The .tex uses Lc != 0 here; separation replaces it.) If F_j = F_{j+1} with
2 <= j <= 4, F_j is invariant under A and C and contains d; C^+ is a polynomial in C, so z is in F_j, hence (0,t) is in S_j: contradiction.

**Lemma 2.** Induct on r. Let u kill F_r on an irreducible r-prefix, x = c_r. uA and u(C-x) are supported on 1..r-1 and kill F_{r-1}, so they are
multiples of e_1^T. So u_i = 0 if i >= 2 and c_i != x, and m_2(u) = 2uAC eta = 0 because (C eta)_1 = 0. If x = 0, all m_k(u), k >= 1, vanish. If x != 0,
m_2 = x^2 (sum over i >= 2 with c_i = x of u_i eta_i) = 0, and again all vanish. Therefore u kills all words of length 1..r, which span {v_1 = 0}. No separation is used.

**Five-stage alternatives.** The .tex argument uses only moments, C diagonal, v_4 != 0, and Lemma 2. It is unchanged.

**Noninvariance (CF_4 not in F_4 if dim F_5/F_4 = 1).** Replace P(c) by P(C) eta and "row sum one" by lambda eta = 1. On the block {c_i = x} the column P(C) eta is
P(x) times the projection eta_x of eta, and x is represented iff eta_x is not in U = F_4. The five classes of P_4(C) eta modulo U (separation through 4) lie in the span of the eta_x, so
at least five x are represented; a block on which eta vanishes is simply not represented. The index for x = 0 is 1, by e_1^T/eta_1. The rest is unchanged:
A g(C) eta - (Jg)(C) eta is in F_4 for deg g <= 3.

**Surplus.** Unchanged with v_i = C^i eta - (element of F_4). Separation through 4 is used for (v_{j+1}, t^{j+1}), j+1 <= 4.

Exhaustive test of Lemma 1 with eta_i in {0,1} (`closure_eta.c`) [F]: if dim F_5 = 4, separation needs rank 10 of the stage evaluations. The largest rank is 7 over
F_7, F_11 and F_13 (2436, 12328 and 22236 five-stage prefixes). Positive control: the analogous degree-4 question needs rank 8, and rank 8 occurs (F_5, F_7, F_11).

## 3. Sections 2.2-2.4 [P]

- **Eigenbasis.** Fl_r = rows supported on 1..r. T_inf and T_inf ∩ Fl_r are C-invariant and C is diagonalizable, so T_inf ∩ Fl_{r-1} has a C-invariant complement in
  T_inf ∩ Fl_r, of dimension 0 or 1. Choosing a generator for each r gives the basis. The eigenvalue is c_r, because the last entry is nonzero. Right
  multiplication by A lowers the last index, so A is strictly triangular in this basis, in the order of decreasing last index.
- **Irreducible.** T_inf = Kb + (positive words in A^T, I-C); positive words vanish at stage 14, b does not. So the positive words span the hyperplane {first coordinate = 0}.
- **Separation** is proved in each of the three places it is used: for the point (pair with bC^a, a <= 4, 5+4 = 9); for T_inf (rows of T_inf are actual rows, so this is the statement proved in 2.2);
  for K^14/N ((n,P) in S_5 with n in N: bC^a n = 0 since bC^a is in T_inf, and P(0) = n_1 = 0).
- **Counting.** F_4 is killed by T_5 (4+5 = 9), dim T_5 >= 11, so dim F_4 <= 3. Symmetric for F'_4. N is in ann(T_5) = F_4, which is in E_5, so dim(E_5/N) = 11 - dim N >= 11.

## 4. The opening

**Lemma 3, by support patterns of s = (s_1,s_2,s_3)** [P] (different order from the author's). s != 0. If l1 = 0, then m = (m_1,0,0,0), and l2 = 0 would give c_5 = 0, uC = 0, m_1 = 0;
so s ~ (1,0,0): (a2). If l1 != 0, put th = l2/l1: (E) (k+2-th)s_{k+1} = (k+1)c_5 s_k. If s_2 or s_3 != 0 then n1 != 0 and (E') (k+1-th')s_{k+1} = (k+1)c_4 s_k, k = 1,2. Patterns (* = nonzero):

| s | consequence |
|---|---|
| *00 | (a1) |
| 00* | (b); 2c_5 m_1 = (2-th)m_2 = 0 |
| 0*0 , **0 | k=2: c_5 = c_4 = 0, so th = 0 by (3); (E), k=1: 3s_2 = 0, contradiction |
| *0* | k=1: c_5 = c_4 = 0, so th = 0; (E), k=2: 4s_3 = 0, contradiction |
| 0** | k=1: th = 3, th' = 2; k=2: s_3 = 3c_5 s_2 = 3c_4 s_2, so c_4 = c_5, th = 0 by (3), contradiction |
| *** | c_4 = c_5 != 0, th = 0: (G) |

Zero nodes and coincident nodes are covered: no division by a node or a node difference occurs. Lemma 4 was re-derived in the same way; its use of irreducibility in (*) is correct.

**Exhaustive classification** (`openings.c`, from the definitions, eta_i = 0 allowed) [F]. All irreducible six-stage openings with dim F_2, F_3, F_4 = 1, 2, 3 and c_2 = 1:

| Field | 6-stage openings | (G): G1 | (a1): G2 | (a2): G2, G4 | (b): G3, G5 | outside the list |
|---|---|---|---|---|---|---|
| F_5 | 1824 | 1104 | 24 | 120, 216 | 144, 216 | 0 |
| F_7 | 22932 | 7572 | 360 | 2520, 4800 | 2880, 4800 | 0 |

In each case G is exactly the space that Lemma 4 assigns to the type.

**The sparse cases do occur over Q** [X] (`sparse_examples.py`). The simplest: stages 2-6 uncoupled (a_ij = 0 for j >= 2) with nodes 1,2,3,4,5. Then F_k = <C^2 1,...,C^k 1>, which is type (a2) with G = G4.
The script gives one rational six-stage opening for each of (a1)/G2, (a2)/G2, (a2)/G4, (b)/G3, (b)/G5. So the sparse cases cannot be dropped from Section 6. I did not determine whether any extends to a separated datum.

## 5. Section 5 [P]

| Statement | Lengths (must be <= 9) and dimensions |
|---|---|
| v exists on 1..7, x on 8..14 | dim T_4 = dim E_4 = 8 > 7 |
| om(1) = 0, g(0) = 0 | v_14 = b_14 om(1); x_1 = g(0) |
| om != 0, g != 0 | F'_4 is injective on stages 11..13, F_4 on stages 2..4 (Lemma 2 and dimension 3) |
| v kills F_5; vA, v(C-c_7) kill F_4 | 4+5 |
| functionals of vA, v(C-c_7) on t..t^4 | 4+1+4 |
| <om g> = 0; <t om g> = 0 | 4+4; 4+1+4 |
| om in X | y in ann(F'_4) = E_5 (3+11 = 14); v y = 0 (supports 1..7 and 9..13); 4+5 |
| g in G | u, q in ann(F_4) = T_5 (3+11 = 14); supports 2..6 and 8..14; 5+4 |

Lemma 5. If v_7 = 0, v(C-c_6) is supported on 1..5 and kills F_4, so it is a multiple of u: (I). If c_7 = c_6, stage 6 of v(C-c_7) is v_6(c_6-c_7) = 0, so there is no q component: (I).
If c_7 != c_6, (c_7-a)<om Phi> = 0 gives (II). The argument never compares c_7 with c_1,...,c_5, so coincidences with them do not matter.

## 6. Section 6, own implementation [X]

`cut_ideals.py` was written from Sections 4-5 of NOTES before I opened `middle_cut.py` or `case_I_I.py`. Charts: first nonzero coefficient of om (and of g) set to 1; these cover all nonzero vectors.
Only c and d are inverted, and only where (G) gives c != 0 or d != 0. Case pairs: 16 monomial + 8 of type G1 x X_j with (I)/(II) + 8 reflected + 4 of type G1 x X1. None is missing.

| Case | Certificate in characteristic 0 |
|---|---|
| (a) | 16 rational matrices of full rank |
| (b) and reflections | 80 ideals = (1), Singular `std` over Q; the 40 unreflected ones also in sympy over Q |
| (I)x(II') | 4 charts = (1), Singular over Q (chart 00: 100 s) |
| (II)x(I') | charts 01, 10, 11 = (1) directly; chart 00 timed out (600 s) and follows from (I)x(II') chart 00 because the two systems coincide under (a,c,om) <-> (e,d,g) (`symmetry.py`) |
| (II)x(II') | 4 charts = (1), Singular over Q. Second proof: (II) and <om J Phi> = 0 depend on c only and have rank 3 for c != 0, so om = om_c, g = g_d, and om_c(s=d), <om g>, <t om g> are polynomials in c, d; two resultants in d, of degrees 18 and 15, are coprime |
| (I)x(I') | charts 01, 10, 11 = (1) directly; chart 00 timed out; the whole case is settled by the elimination below |

**(I)x(I').** om = s kap(s). The three conditions (I) have rank 3 unless (t-a)(t-c) divides Q: a dependence is a polynomial t rho(t), deg rho = 4, orthogonal to P_3 for the weight 1-t, so rho ~ Q.
<om J Psi> = 0 is implied by (I) and <om J Phi> = 0. With F = the 4x4 determinant, om in X1(d,e) iff kap(d) = 0 and e(2r_0 + d r_1 + d^2 r_2) = d r_0, where kap = (s-d)(r_0 + r_1 s + r_2 s^2).
- Res_a(F, kap(d)) = const Q(c)^3 S(c,d) and Res_a(F, F^h) = const d^12 Q(c)^9 U(c,d), with F^h = F(e,d) made homogeneous, so no denominator is divided out.
- Q(c)Q(d) != 0: gcd(Res_d(S,S^), Res_d(S,U)) is constant (degrees 225, 648), where S^(c,d) = S(d,c).
- Exactly one of Q(c), Q(d) zero: degrees 48 and 144, constant gcd.
- Q(c) = Q(d) = 0: 42F = lc_a(F)(Q(a)-Q(c))/(a-c) mod Q(c), and lc_a(F) is prime to Q, so a is another root of Q; likewise e. The equations for om in X1 then generate (1) over Q (both charts).

**Comparison with the author's code.** Read afterwards. The auxiliary polynomials F_I, K_I(1-d), K_II(1-d) and their reflections vanish on all solutions, so adding them is legitimate (and my runs do without them).
The factor d^12 is dropped only with d != 0, and the powers of Q(c) only when Q(c) != 0 (in the reflected use, Q(d) != 0). Step (iii) clears denominators by homogenizing, so the case where the coefficient of e vanishes is included.
S, U and the gcd constants agree with mine. I reran `run_all.sh`: 52 ideals UNIT, "CASE I x I': EMPTY".

Positive controls: without (I), (II) the equations vanish to 1e-62 at the relaxed solution; in the symmetric branch they give over Q a nonunit ideal of multiplicity 20, with an irreducible polynomial of degree 20 in c (as NOTES Section 8 says).

## 7. Soundness tests

**(a) Relaxed solutions** [N] (`steps.py relaxed`; my word enumeration, only the matrices come from the author). Both satisfy all 512 conditions (residuals 8e-61, 3e-56). They satisfy D(1); the point and its reflection are irreducible and separated, with
dim F = 0,1,2,3,5; Lemma 2, type G1, the cut 7|8, every pairing of Section 5, om in X and g in G hold. (I) and (II) both fail, and C has geometric multiplicity 1 at the double nodes of stages (6,7) and (8,9),
and 2 at stages (4,5) and (10,11). So exactly the diagonal-C step of Lemma 5 excludes them.

**(b) Real methods** [M], [N] (`steps.py methods`): Butcher (6,7), Cooper-Verner (8,11), Stepanov (10,15), three Cat(6,7) points, and all reflections. All applicable statements hold.

| Method | dim F_1..F_5 | dim F'_1..F'_5 |
|---|---|---|
| (6,7), four points | 0,1,2,4,5 | 0,1,2,4,5 |
| Cooper-Verner (8,11) | 0,1,2,4,6 | 0,1,2,4,6 |
| Stepanov (10,15) | 0,1,2,4,6 | 0,1,2,3,5 |

(Separation, and so the meaning of these numbers, is guaranteed only through p/2.)

**(c) Adapting the proof to existing methods.**
- **(10,15).** Stepanov's method has a clean cut 8|9: v in T_4 on 1..8, x in E_4 on 9..15, <om g> = <t om g> = 0. The whole argument holds for the reflected half: type G1, partner on reflected stages 1..7, the pairings, om in X1,
  and Lemma 5 with alternative (I), through equal nodes. What breaks is the other half: dim F_4 = 4, so Lemmas 3 and 4 give no G, and v reaches stage 8. At 15 stages the count leaves one spare dimension, which is what allows dim F_4 = 4. The proof does not exclude 15.
- **(8,11)** (`order8_adapt.py`). With levels 3+4 = 7, Cooper-Verner has a clean cut 6|7 and dim F_3 = dim F'_3 = 2. All adapted statements hold. The left partner uses stages 1..6, so it meets a two-dimensional space of rows killing F_3 instead of the one-dimensional space that
  ten stages would give on both sides; the equations have this method as a solution.
- **(6,7).** The row of T_2 is on 1..4 and the column of E_2 on 4..7. They overlap at stage 4, and <om g> != 0.

## 8. Corrections (replacement text)

1. **Section 1, second remark** ("Nothing in the proof of dim F_5 >= 5 uses eta = 1 ..."). Replace by the proof in Section 2 above, or by: "The .tex states these lemmas for tableaux. For data the proofs are the same with c^j replaced by C^j eta, with these changes:
   (i) in the growth lemma, d = 0 gives C eta = 0, which contradicts separation; (ii) an abscissa x is represented if some row lambda on its block kills F_4 and has lambda eta = 1, which happens iff the projection of eta on the block is not in F_4; (iii) the row for x = 0 is e_1^T/eta_1."
2. **Section 2.3**, after "distinct last indices", insert: "(T_inf ∩ {rows on 1..r-1} is C-invariant, so it has a C-invariant complement in T_inf ∩ {rows on 1..r}, of dimension at most 1)".
3. **Lemma 3**: replace "(moments up to a common factor)" by "(m and s each up to its own nonzero factor)".
4. **Section 7**, "The sparse cases ... were not met numerically; they rest on the proof alone." Replace by: "The sparse cases were not met in this random search, but they occur over Q: `realization/checks/cat10/sparse_examples.py` gives a rational six-stage opening for each of (a1), (a2), (b) and each of G2-G5."
5. **Section 7**, "Nothing here excludes these cases: Section 5 needs ... which is specific to 14 = 2*7 and dim T_4 = dim E_4 = 8." A clean cut is not specific to 14 stages. Replace by: "At (6,7) the corresponding row and column overlap at stage 4. A clean cut also occurs in methods that exist (8|9 in
   Stepanov's (10,15) method). What is specific to 14 stages is that dim F_4 = dim F'_4 = 3 on both sides and that the cut is 7|8, so that Lemmas 4 and 5 apply on both sides."
6. **Consequences**: after "linear non-autonomous systems" insert "(for tableaux with c = A1)". Methods with c != A1 are not covered by Theorem 1 or by the .tex.
7. **Section 8**: replace "So Sections 2-5 lose nothing, and any proof" by "So the conclusions of Sections 2-5 other than Lemma 5 are consistent, and any proof". The existence of these solutions is numerical.

## 9. Consequences [P]

Theorem 1 plus the bound s >= 14 of the .tex gives s >= 15 for every tableau with c = A1 over a field of characteristic 0 that satisfies the caterpillar conditions of order 10. Order 10 on y' = M(t)y is equivalent to these conditions (`writeup/proof/proof.tex`, Theorem "linear";
stated there for real tableaux, and the coefficient comparison is the same over C). Nonlinear order 10 implies them. Stepanov's method is real with 15 stages; `verify_stepanov15.py 10`, rerun here, reports all 1205 conditions exact. So the minimum is 15 over R and over C, for both problems.
Nothing follows about the minimum over Q, where only s >= 15 is proved, or about the weighted systems with m >= 1.

## 10. Commands

Local (seconds each, from this directory): `python3 cut_ideals.py mono`; `python3 b_sympy.py`; `python3 symmetry.py`; `python3 sparse_examples.py`; `python3 steps.py relaxed`; `python3 steps.py methods`; `python3 order8_adapt.py`;
`cc -O2 -o openings openings.c && ./openings 5` (F_7: a few minutes); `cc -O2 -o closure_eta closure_eta.c && ./closure_eta 7 5` (control: `./closure_eta 7 4`).

Workstation (one core per job; SING = Singular, PY = Python with sympy and python-flint):
- `python3 cut_ideals.py write q 0; ./run_cases.sh q CORE 600 $SING` (96 ideals over Q; `write m 32003` for the modular first look).
- (I)x(I'): `$PY case_II_res.py; $PY case_II_fin.py`; `python3 case_II_own.py IIq 0`, then run `sp2_0`, `sp2_1` with `run_cases.sh`. (In file names, `case_II_own/res/fin` mean "case I, I'".)
- (II)x(II') by resultants: `$PY case_II_II_res.py`. Controls: `python3 control.py c0 0`, then run `c0s`.

Logs are in `logs/`. Runs that did not finish, and are not used: `G1_X1_I_I_00` and `G1_X1_II_I_00` over Q (600 s), `gen_all` over Q (stopped after about 12 minutes), `I_II_generic` over Q (900 s), and the full control ideal modulo 32003 (300 s).
`gen_all` modulo 32003 is not the unit ideal, as expected: its 144 points are the special ones with Q(a) = Q(c) = Q(d) = Q(e) = 0, where the minor vectors vanish; `sp2` excludes them.
