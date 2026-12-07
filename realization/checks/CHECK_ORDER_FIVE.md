# Check of realization/order_five/NOTE.md

Date: 2026-12-07. The note was not edited. `order5.py` was written and run before I opened the author's `check_order_five.py`; afterwards I
read the start of that script and ran it, and its output agrees with mine.

Labels: **[P]** re-derived by hand; **[E]** computed exactly with my own code; **[Q]** compared with the source.

## Verdict

**Correct after small fixes.** The Lemma, the solution of the relaxed problem, the Jordan types, the list of exceptional points and the
Fehlberg statement are all right. One mathematical statement lacks a hypothesis (the curve on plane III, fix 1), and one summary sentence does
not describe Butcher's 1965 proof exactly (fix 2). Fixes 3 and 4 are about wording.

## Section 1

| Claim | Status |
|---|---|
| c_2 = a_21 != 0 at s = 5; C_ii unchanged by lower triangular changes of basis | ok [P] |
| Model K[t]/(t^p) of dimension p | ok [P]; in Zhang's COMPLETIONS file [Q] |
| Single Hankel block: a+d+r <= p | ok [P]; attained by the one-entry block A^{p-1} |
| Rank alone at most ceil(p/2) | ok [Q]. For words it follows for all p: with longest prefix U and longest suffix V, U+V <= p-1 and the rank is at most min(U,V)+1 [P]. I did not repeat the exhaustive run for p <= 7. |

## Section 2: the Lemma (s >= 6)

| Step | Status | What was checked [P] |
|---|---|---|
| Truncation to b_s != 0 | ok | Removing the last stages is the quotient by span(e_{r+1},...,e_s), which lower triangular A and C preserve. ker X^2 = ker X says that 0 is at most a simple root of the minimal polynomial, and the minimal polynomial of a quotient divides it. Applied to X = C and X = Y. |
| X^dagger | ok | By the Chinese remainder theorem h exists with h(0) = 0 and x h = 1 modulo the part of the minimal polynomial prime to x. |
| 1. V_1E_2 = 0 | ok | All words have length at most 4. |
| 2. z != 0 | ok | Uses c = C1, so C^dagger C c = C C^dagger C 1 = c. This is where semisimplicity at 0 enters. |
| 3. dim E_2 = 4 | ok | bz = bCz = 0; the 2x2 determinant is 1/8 - 1/9. |
| 4. h_2 not in U | ok | bY YY^dagger = bY is the only use of semisimplicity at 1. U is preserved by AY^dagger, which is nilpotent. w1 = 1/2. |
| 5. h_1 != 0 | ok | 4 + 2. |
| 6. h_1 = 0 | ok | Column s of Y is (1-C_ss)e_s, so C_ss = 1 and Ye_s = 0 for triangular C too. bC^a e_s = b_s for a <= 2; bC^2 z = 0 has length 4. The determinant is 1/120 - 1/144, so beta = gamma = 0 and b_s = 0. Total 4+1+1. |

Sharpness: Kutta-Nystrom (c_6 = 4/5) gives 4+2; Dormand-Prince (c_6 = 1, h_1 = 0) gives 4+1+1 [E].

## Section 2: the two tables

All formulas were checked with symbolic entries for general lower triangular C [E].

| Line | "Uses" | "Lower triangular C" | Source [Q] |
|---|---|---|---|
| T1 | ok | ok: the product is [[1/6,1/12,0],[1/12,1/20,0],[0,0,0]] and stage 5 drops out | HNW (5.1)-(5.3) |
| T2 | ok | ok: z_2 = -C_22 c_2/2 | HNW, via Lemma 1.4 |
| T3 | ok | ok. The lemma needs z != 0 on stages 2-4; this follows from z != 0 because bz = 0 and b_5 != 0 | HNW after (5.3) |
| T4 | ok | ok, after C_44 = 1: g'_4 = b_5 a_54 (1-C_55) | HNW (5.4) |
| T5 | ok | ok: -b_5 C_54 (A^2c)_4, exact value 1/120 | HNW (5.5) |
| Z1, Z2 | ok | ok: the path factorizations PQ = JL use only triangularity [P] | Zhang (2)-(4). c_2(c_5-1) = 0 also uses c_3(c_5-1) = 0 |
| Z3, Z4 | ok | ok: b_5 C_54 (A^3 1)_4, exact value -1/120 | Zhang (5) |
| Butcher 2009, Thm. 5 | ok | ok: the 2x2 minors generate exactly <C_22(C_44-1), C_22(C_55-1)> | Butcher's (6) and the text after it |
| Butcher 1965, Lemmas 5, 6, 9, 10 | described correctly in the text | see fix 2 | Lemma 10 omits i = 4 "since c_4 = 1" |

## Section 3

| Claim | Status |
|---|---|
| Normal form leaves no freedom | ok [P]. k!A^k 1 is a basis with triangular transition matrix; an automorphism fixing 1 and commuting with A is the identity. |
| C is determined by its nodes; the matrix at p = 5 | ok [E], p = 3..7. It holds for every p [P]: for each column the one-C words give a square system with the Gram matrix of the weight t^{j+1}. |
| Remaining conditions are exactly c_i(c_j-1) = 0, i >= 2, j >= i+2 | ok [E]: equality of ideals, both inclusions, p = 3..7 (1, 3, 6, 10 generators for p = 4..7) |
| Three planes; counts 3+2+0, 3+1+1, 4+0+1; generic blocks 3 at 0, 2 at 0, 2 at 1 | ok [E] |
| No solution has diagonalizable C | ok [P] |
| Points with a single 2x2 block | complete [P,E]; see below |
| Zhang's limit tableau | ok [E]: all 16 caterpillar conditions and the 17th; its entries match the leading coefficients in his `five-exact.json` [Q] |
| Fehlberg, m = 2, is the point (0,0,1,3/5,1) | ok [E]; see below |
| The 17th tree | ok on planes I and II; **plane III needs fix 1** |
| p = 6, 7: nilpotent part of rank p-4 | ok [E] for all patterns 0^h,x,y,1^k with h,k >= 1, at one choice of x, y each |

**Completeness of the single-block list.** A solution has one block of size 2 and is otherwise diagonalizable exactly when 5 minus the sum of the
geometric multiplicities is 1. On plane I the leading 3x3 block is one Jordan block of size 3, so the number is always at least 2. On planes II and III, if
the other nodes are distinct, the number is always 1. On every line where two further nodes coincide it is 2 generically. Solving for the rank drops
on those lines, and checking all intersections, gives exactly the six points of the note.

**Fehlberg.** I used (13.15)-(13.16) and Table 13.1 of Hairer-Norsett-Wanner I: theta = (m+1)/(m+3) = 3/5 at m = 2, nodes 1, theta, 1. In the PDF text the entry a_21 could
be read as theta^m/(m+3) or theta m/(m+3); only theta^m/(m+3) satisfies the conditions. With it all 17 conditions hold (the 17th with the product of
K[X]/(X^2) x K^3), and the change of basis to the normal form gives C(0,0,1,3/5,1) exactly.

**The 17th tree.** My formulas for the determinant of (1, C1, ..., C^4 1) are: plane I, -(5x-4)/4; plane II, -(5x-3)(20xy-15x-15y+12)/36;
plane III, (5x-2)(10xy-5x-5y+3)^2/72. On plane III the residual b(Ac.Ac) - 1/20 is

    -x^2 (5y-2)(40xy-15x-15y+6) / (48 (5x-2)(10xy-5x-5y+3)^2).

Both examples in the note are right: (0,1/4,1/2,1,1) fails with residual -1/1152, and (0,1/4,2/5,1,1) holds.

## Sections 4 and 5

- The count values 6, 7, 9, 10, 12 are right. The general count is now checked: see `CHECK_THREE_HALVES.md`.
- Zhang's files [Q], revision 142293ce: the paths exist and the descriptions are accurate, apart from fix 3. `clock-localized-tail/README.md` does derive
  x_i(x_j-1) = 0 in the basis A^i eta and reaches its contradiction in a leading 3x3 quotient and a trailing 2x2 block.
- Verner 1996 [Q], Sections 2-4: q^k, the orthogonality conditions and the null-space basis are described accurately. See fix 4.

## Corrections

1. **Missing hypothesis.** Replace "For $x\ne0$ it holds exactly when $y=\frac25$ or $40xy-15x-15y+6=0$" by
   "On plane III, $\mathbf 1$ is cyclic exactly when $(5x-2)(10xy-5x-5y+3)\ne0$. At such points with $x\ne0$ the condition holds exactly when $y=\frac25$ or
   $40xy-15x-15y+6=0$". Without this the statement includes points where the product is not defined, for example $(0,1,\frac25,1,1)$. The same remark applies to "automatic on planes I and II":
   add "(where $\mathbf 1$ is cyclic)". At Fehlberg's point $\mathbf 1$ is not cyclic, so there the product must come from $K[X]/(X^2)\times K^3$, not from $K[C]$.
2. **Butcher 1965 in the summary.** The Answer says that all the proofs exclude the block at node 1 "through $C_{54}=0$ when $c_4=c_5=1$". Butcher's Lemma 10 drops stage 4
   from sums weighted by $b(I-C)$ when only $c_4=1$ is known. For triangular $C$ that entry is $b_4(1-C_{44})-b_5C_{54}=-b_5C_{54}$, so he uses $C_{54}=0$ one step earlier. Replace by
   "(through $C_{54}=0$ once $c_4=1$; in the textbook proof and in Zhang's, only after $c_5=1$ is also known)".
3. Replace "proves the approximate version of $c_i(c_j-1)=0$ for all $p$" by "proves the approximate version of $c_i(c_j-1)=0$, $j\ge i+2$, for real tableaux and every $p\ge4$".
4. Verner. Replace "We found no stage lower bound and no dimension count of this kind in the paper" by "The introduction cites Butcher's lower bounds. We found no proof of a stage lower bound;
   the only dimension statement we found is that the null space used in the construction has dimension $p-3$".

## Script

`python3 order5.py` (about 3 s), run from `realization/checks/`. Sections A-H of its output correspond to the claims above. The literature was read from the PDFs in
`literature/` by text extraction; for Verner I read Sections 1-3, the start of Section 4 and the closing paragraph, and searched the rest by keyword.
