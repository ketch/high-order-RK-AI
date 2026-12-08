# Check of `../../one_more/order16_29/NOTES.md`: order 16 with 29 stages, ends of type B

Date: 2026-12-08. Check by one AI agent; not peer reviewed, not formalized.

| statement | verdict |
|---|---|
| Proposition 1 (a), (b), (c) | **correct**, over every field of characteristic 0 (Section 2) |
| Theorem 2 | **correct, over every field of characteristic 0**, also when nodes coincide or are 0 (Section 4) |
| Equation (E) | **correct**; new proof by hand (Section 3, Lemma 3) without computer algebra and without exceptional values. It replaces the programs and the quoted cases |
| Quoted facts: Piv F_6, Piv F_7, R_5(9) faithful, (Fa), list of states | **proved here** (Section 3). Theorem 2 no longer rests on unchecked notes, only on [SP] |
| Section 5, list of remaining cases for 29 stages | **complete** |
| Section 5, "if the table were closed without using K, d_8 >= 12 would hold for all methods" | true as an implication, but **the table cannot be closed without K**: stored methods of orders 20 to 23 have dimensions 5, 7, 9, 11 at the right end (Section 6) [N] |

**The lower bound at order 16 stays 29.** Closing the remaining cases *with* K would give 30 at order 16 and nothing at other orders.

Labels: [P] proved by hand here; [X] exact over Q; [M] modulo primes; [N] numerical; [Q] quoted. [SP] = `writeup/proof/short_proofs.tex`.

## 1. Notation and exact hypotheses

A is strictly lower triangular, C = diag(c_i), eta the starting column (the column of ones for a method), b the weights. E_k: span of the columns w eta, w a word in A, C of length <= k. F_k: those with polynomial 0. Hats: the same for the rows bw. d_k = dim F_k, h = bA-b(1-C).
P_k: polynomials of degree <= k. V_k = tP_(k-1). J: integral from 0. <f>: integral over [0,1]. Z = A^2-CA+AC. A *pivot* of a space of columns is a stage where some column of it has its first nonzero entry; Piv: set of pivots.
R_k(m): rows on the stages 2..m orthogonal to F_k, compared at stages >= 2. r in R_k(m) acts on V_k by f -> r f(C)eta. *Faithful*: only r = 0 acts as 0. U_k(m): the f in V_k killed by R_k(m).
For r in R_k(m): rA and r(C-c_m) are in R_(k-1)(m-1), rC is in R_(k-1)(m), and rA acts as f -> r(Jf), rC as f -> r(tf).
(K0) [SP, fact (b) before lem:onestep]: a row r orthogonal to F_2 with rA = 0, rC = la r is 0.
(Z) For r in R_k(m) the row rZ is in R_(k-2)(m-1) and acts as 0, because J^2-tJ+Jt = 0.

*Minimality.* (K0) needs that the words w eta span all columns. This holds for a tableau with the fewest stages, in particular for 29 stages at order 16. For another method the theorem is about the reduced tableau ([SP], lem:min), and reduction does not increase any dimension.
*Where the order is used:* only in lem:opening (p >= 8) and in lem:two (d_8 >= 11, p >= 12), and there must be at least 14 stages. The other end, b and K are not used. So Theorem 2 holds for every p >= 12.

## 2. Proposition 1 [P]

A method of order 16 with 29 stages is minimal, since 29 is a lower bound.
(a) n >= dim E_8+dim hat-F_7 = 9+d_8+dim hat-F_7. If h != 0, then dim hat-F_5 >= 6 (`../../order12/NOTES.md`, Section 2; I went through (i) to (iv) and found no gap), so dim hat-F_7 >= 10 by lem:two and n >= 9+11+10 = 30. So h = 0, and lem:end gives c_29 = 1; b_29 != 0 by lem:min.
With h = 0, 29 >= 9+11+9 is an equality. So d_8 = 11 and dim hat-F_7 = 9, and since d_5 >= 5 and each step adds at least 2, d_5, d_6, d_7 = 5, 7, 9. The reflected method gives the rest. E_8 is contained in Ann(hat-F_7), and both have dimension 20.
(b) A row of weight 0 kills e_29 (lem:end (b)), so e_29 is in Ann(hat-F_7) = E_8. Its polynomial P has P(0) = 0 and <t^a P> = bC^a e_29 = b_29 for a <= 7. So P = tQ with Q of degree <= 7 and <t(1-t)Q t^a> = 0 for a <= 6; Q is a multiple of L. <K> = 1/72 (`hand.py` [X]) gives P = 72 b_29 K.
(c) e_29-72 b_29 K(C)eta is in F_8; a row on 2..28 orthogonal to F_8 kills it and e_29, and b_29 != 0. QED
Only the conditions of linear problems are used.

## 3. The first ten stages, with full proofs [P]

Hypotheses: d_4 = 3 (so d_j = j-1 for j <= 4), d_5, d_6, d_7 = 5, 7, 9. By lem:opening c_4 = c_5 != 0; scale t so that it is 1. r_4, r_5 act as f -> int_0^1 f on V_3 and f -> f(1) on V_4. Piv F_5 = {2..6} (lem:six).

**Lemma 1 (Fa).** *If R_(k-1)(m-1) is faithful and k >= 2, then R_k(m) is faithful.* Let r in R_k(m) act as 0. rA acts as 0, so rA = 0. r and rC lie in the kernel of the action of R_(k-1)(m) on V_(k-1), of dimension <= 1, because R_(k-1)(m-1) has codimension <= 1. So r = 0 or rC = la r, and r = 0 by (K0).

**Stage 6.** R_4(6) = <r_5,r_6>. r_6A is in R_3(5) = <r_4,r_5>. After subtracting a multiple of r_5, r_6(t^i) = al i for i = 2, 3, 4. al = 0 gives r_6A = 0 and r_6(C-c_6) = 0, against (K0). With al = 1 the moments of r_6(C-c_6) = g r_5+g' r_4 give g = 7-6c_6, g' = -12(1-c_6) and c_6 r_6(t) = 1. So c_6 != 0 and
N_6 = f'(1)+(1/c_6-1)f'(0). If c_6 = 1, then g = 1, but r_6(C-1) is 0 at stage 5 and r_5 is not. So c_6 is not 0 or 1.

**Stage 7.** R_5(7) = <r_7>, r_7A = a r_5+b r_6, r_7(C-c_7) = p r_5+p' r_6. The second difference of the moment equations i = 2, 3, 4 is 2b(1-c_7/c_6) = 0.
- *b = 0 (opening I).* a != 0 as before; a = 1: N_7(t^i) = i for i = 2..5, p' = 1-c_7, p = 1, c_7 N_7(t) = 1-(1-c_7)/c_6. c_7 = 0 would need c_6 = 1. c_7 = 1 would give r_7(C-1) = r_5, impossible at stage 5. c_7 = c_6 would need p' = 0 (stage 6), so c_7 = 1.
 So c_7 is not 0, 1, c_6, and N_7 = f'(1)+d f'(0), d = -(1/c_6-1)(1/c_7-1), not 0 and not 1/c_6-1. U_4(7) = <q>, q = t^2(t-1)^2.
- *b != 0 (opening II).* c_7 = c_6 =: k, so p' = 0 (stage 6) and N_7(t^(i+1))-k N_7(t^i) is constant: N_7 = f(k)-a f(1) up to a factor (the coefficient of f(k) is not 0, otherwise b = 0). U_4(7) = <q>, q = t(t-1)(t-1/2)(t-k).

R_4(7) (dimension 3) is faithful in both cases.

**Lemma 2. Piv F_6 = {2..8}.** Stage 7 is a pivot: a row in R_6(7) has rA and r(C-c_7) in R_5(6) = 0. Suppose r in R_6(8) ends at stage 8, y = c_8. Then rA = l r_7 and r(C-y) = m r_7. If l = 0, then rZ = -m r_7A = 0 by (Z), since it is in R_4(7), which is faithful; so m = 0, because r_7A != 0, and r = 0 by (K0). So l = 1.
rZ = r_7(C-y)+(1-m)r_7A is in R_4(7) and acts as 0, so it is 0. The entry at stage 7 gives c_7 = y. Then r(C-y) is 0 at stage 7, so m = 0 and **r_7(C-y) = -r_7A**. In opening II c_6 = c_7 = y, so the left side is 0 at stage 6 and b = 0, a contradiction. In opening I the moments give i+2 = y i for i = 2, 3, a contradiction. QED
No Groebner basis and no condition 6k^2-15k+10 != 0 is needed.

**States.** R_5(8) = <r_7,r_8>. Let N_8(q) != 0 (this is "alpha or beta"; N_8(q) = 0 is gamma). Then R_4(8) is faithful, and so is R_5(9) (Lemma 1), and dim U_5(9) = 5-3 = 2. R_6(9) = <rho>, rho ends at stage 9. Write rho A = a r_7+b r_8.
Applying rho to (t-c_9)Jq = J^2q+J(tq)-c_9Jq gives b(c_8-c_9)N_8(q) = 0: alpha (b = 0) or beta (c_8 = c_9). Stage 9 is a pivot of F_7, since R_6(8) = 0.

**Lemma 3 (equation (E)).** *Let N_8(q) != 0. There is no row phi in R_7(m), m >= 10, with phi A = g rho, g != 0, and phi(C-la) = n1 rho.*
*Proof.* Scale g = 1, y = c_9. phi Z = rho(C-la)+(1-n1)rho A lies in R_5(9) and acts as 0 on V_5. R_5(9) is faithful, so it is 0. The entry at stage 9 is rho_9(y-la), so **la = y**. Then phi(C-y) = n1 rho is 0 at stage 9, so **n1 = 0**, and rho(C-y) = -rho A = -(a r_7+b r_8).
In the state beta c_8 = y, so the left side is 0 at stage 8 and b = 0. So rho A = a r_7 in every case, and a != 0 by (K0).
The moments of rho(C-y) = -rho A are (i+2)rho(t^(i+1)) = y(i+1)rho(t^i), i = 1..5. So rho(t^i) = const y^i/(i+1), i = 1..6, where the constant is not 0 if y != 0. If y = 0, then rho(t^i) = 0 for i >= 2, so rho A acts as 0, against a != 0. If y != 0, then N_7(t^j) is proportional to y^j/((j+1)(j+2)) for j = 1..5.
Opening I: j(j+1)(j+2) = 24, 60, 120 for j = 2, 3, 4 would be geometric, but 60^2 != 24*120.
Opening II: N_7(t^j) = k^j-a satisfies the recurrence with the roots 1 and k. So y^2(j+1)(j+2)-(1+k)y(j+1)(j+4)+k(j+3)(j+4) = 0 for j = 1, 2, 3. It has degree 2 in j, so all coefficients vanish: y^2-(1+k)y+k = 0, 3y^2-5(1+k)y+7k = 0, 2y^2-4(1+k)y+12k = 0. These give y^2 = k and y^2 = 4k, so k = 0, a contradiction. QED

**Corollary. Piv F_7 = {2..10}** for alpha and beta: a row phi != 0 in R_7(10) has phi A, phi(C-c_10) in R_6(9) = <rho>, and phi A != 0 (otherwise phi Z = -n1 rho A = 0 in the faithful R_5(9), so n1 = 0 and phi = 0 by (K0)). This contradicts Lemma 3.
Here rho A != 0: otherwise rho kills t^2..t^6, so rho C acts as 0 on V_5 and is 0 in the faithful R_5(9), and rho = 0 by (K0).

**Comparison with the notes.** For functionals alone, (E) does have the solutions listed there, and three remarks are needed.
- II alpha with 6k^2-15k+10 = 0 (la = c_9, n1 = 2) and I beta with 2y^2-6y+5 = 0 (la = c_9, n1 = 1) have no real points, but they are solutions over fields that contain the roots. "Not real" is therefore not enough for other fields. The entry at stage 9 (n1 = 0) excludes both, over every field. *This repair is mine.*
- "I alpha, I beta: no solution" in Section 3 of the notes is not literally right for functionals, because of the second point.
- y in {0,1,k} needs no separate treatment in Lemma 3.

## 4. Theorem 2, step by step [P]

Hypotheses: those of Section 3, N_8(q) != 0, U_5(11) = 0 (type B), dim(U+JU+tU) = 5 for U = U_6(12). R_5(11) has dimension 10-5 = 5 and kills no polynomial of V_5, so it is faithful; by Lemma 1 R_6(12) and R_7(13) are faithful.

| step | result of the check |
|---|---|
| 0 | correct. m kills t^2..t^7, so mC acts as 0 on V_6; uses R_6(12) faithful, then (K0) with la = 0 |
| 1 | correct. Columns of E_5 that vanish on 1..9 form a space isomorphic to U_5(9) (a column of F_5 that vanishes on 2..6 is 0), of dimension 2. By type B the map to the entries 10, 11 is injective, so it is onto. Z is strictly lower triangular, so Zv vanishes on 1..10, and Zv = 0 since Piv F_7 = {2..10}. The three entries of Z on the block vanish. c_10 = c_11 = c_12 with both subdiagonal entries nonzero contradicts the entry (12,10) |
| 2 | correct. dim M = 11-9 = 2. If m ga = 0 on M (also if the block of A is 0), MA is in <rho> and Step 0 is contradicted. If all three nodes were equal, phi_b would be an eigenvector, against (E). So exactly two nodes are x, and ga, de are supported on them. phi_b = 0 is excluded in the same way |
| 3 | correct. fZ is in R_6(11), a subspace of the faithful R_6(12) |
| 4 | correct. "m is 0 at every stage with node y" holds because m = f(C-y). Every stage of the block is used only through its node, so coincidences with nodes outside the block play no role. y = x and y = w are treated; any other y contradicts phi_z != 0 |
| 5 | correct. This is the only place where dim(U+JU+tU) = 5 is used |
| 6 | correct; formula for f'Z recomputed. In the case a = 0 also l' = 0 must be excluded: then m'A = 0, m' = 0, f' = 0, as in Step 4 |

No step divides by a number that can vanish. Rows are equated only in R_5(9), R_6(12), R_6(13), which are faithful. Stages 13 and 14 exist and are not pivots because d_8 = 11 and n >= 14.
**Conclusion: Theorem 2 is proved for every field of characteristic 0 and every order p >= 12, given [SP].**

## 5. Computational controls

**Openings built from the definitions [M]** (`ends.cpp`, own code, no formulas for states). Random openings with nine stages and the orders required by the dimensions, then *all* stages 10, 11, 12 of orders 6, 7, 7, then all stages 13, 14 of order 8, up to recombination of stages with equal nodes. (*Order k* of a stage: it is not a pivot of F_k.)
Every new stage is tested against the definition of F_k. A solution space with more than one free parameter is only sampled; this happened 42, 495 and 0 times for P = 31, 19, 43. The last opening of each run may be cut off by the time limit.

| P | type B, dim(U+JU+tU) = 5: openings with 12 stages | with a stage 13 of order 8 | with stages 13 and 14 of order 8 |
|---|---|---|---|
| 19 | 1108 I alpha, 70 I beta, 2870 II alpha, 204 II beta | 30, 0, 300, 12 | **none** |
| 31 | 844, 24, 1940, 154 | 36, 0, 93, 0 | **none** |
| 43 | 591, 9, 1957, 33 | 18, 6, 60, 0 | **none** |

As the proof says, the block always has exactly two distinct nodes, c_13 = w, R_6(13) is faithful, and no stage 10 of order 7 occurs for alpha or beta.
*Negative controls:* type A and gamma openings with stages 13 and 14 of order 8 are found in all runs (`logs/ends_*.log`), so the program can see d_8 = 11. Type B with dim(U+JU+tU) = 4 occurred 8 times (P = 19), without a stage 13; this decides nothing.
`words.py` recomputes the dimensions of samples from all words of length <= 8: 3, 5, 7, 9, 11 for the 40 stored openings with 14 stages (types A) and for the stored ones with 12 and 13 stages.

**Equation (E) for functionals [M]** (`eqE.py`): all states modulo 17, 19, 23, 31, with all values of k, y, also y in {0,1,k} and the roots of the exceptional polynomials where they lie in the field. For alpha and beta every solution has la = c_9 and n1 in {1,2}, never 0, as Lemma 3 requires.
**Identities [X]:** `hand.py`.

**Stored methods [N]** (`dims.py`, 130 digits, both ends; `logs/dims_*.log`): orders 12 to 31. No contradiction. **Every stored end with d_5, d_6, d_7 = 5, 7, 9 is of type A** (dim U_5(11) = 1), so no stored method is in the scope of Theorem 2, and they are only a weak test.
The gap between accepted and rejected pivots is at least 30 orders of magnitude, except at the right end of the method of order 31 (1e-34 against 1e-38), whose dimensions are not reliable.

## 6. What would follow from the remaining cases

**The list is complete [P].** d_5 = 5 gives d_4 = 3 or 4. For d_4 = 3 either N_8(q) = 0 (gamma) or the state is alpha or beta; then U_5(11) != 0 (A) or = 0 (B); for type B dim(U+JU+tU) is 5 (excluded) or <= 4.
With 29 stages each end must also kill K (Proposition 1). So excluding *these ends with K* at one end is enough for the bound 30 at order 16.

**d_8 >= 12 is false for methods in general [N].** dim F_k at the right end (the left end of the reflected method; h = 0):

| method | d_4, ..., d_10 at the right end | state |
|---|---|---|
| order 20, 47 stages | 3, 5, 7, **9, 11**, 14, 19 | II, type A, dim(U+JU+tU) = 5 |
| order 21, 52 stages | 3, 5, 7, **9, 11**, 14, 19 | same |
| order 22, 56 stages | 3, 5, 7, **9, 11**, 14, 19 | same |
| order 23, 60 stages | 3, 5, 7, **9, 11**, 14, 18 | same |

(Files: `README.md` at the project root.) The numerical methods of orders 24 to 30 have d_8 = 11 at the right end too. These are the openings of `../../moderate/explicit20to22/NOTES.md`, Section 3, which already says "this is d_8 = 11"; c_6/c_5 = 0.1493... is the root of the quintic given there, to more than 70 digits.
They are methods of order >= 16, so the row "type A" of the table in the notes cannot be closed without K or another use of the number of stages. Existence of exact methods near these decimals is proved elsewhere in the project [Q]; that the exact ones have d_8 = 11 is numerical here.

**For the record, the implication [P].** If d_8 >= 12 held at every end (it does not), the count of thm:higher would give 30 at p = 16, 5q-9 for p = 2q >= 18 and 5q-6 for p = 2q+1 >= 17.
For odd p the case h != 0 without an end column needs a small addition: there lem:two holds already for k = 4, because the moments start at j = 0 (equations (rec), (quad), (cubic) then hold for j = 1..4, j = 2, 3, 4 and j = 1..4). With lem:typezero this gives dim hat-F_k >= 2k-3 for k >= 5. *This addition is mine.*

**A target that the stored methods do not refute: d_9 >= 14 at every end** (the bound now is 13; the smallest value seen is 14). It would follow from d_8 >= 12 by lem:two, so by Theorem 2 it holds for type B with dim(U+JU+tU) = 5; it is open for the other ends. If proved for all methods, it would give [P, same count]:

| p | 18 | 19 | 20 | 21 | 22 | general |
|---|---|---|---|---|---|---|
| bound now | 34 | 37 | 39 | 42 | 44 | 5q-11, 5q-8 |
| with d_9 >= 14 | 35 | 39 | 41 | 44 | 46 | 5q-9 for p = 2q >= 20, 5q-6 for p = 2q+1 >= 19 |

**Order 17 with 34 stages:** the consequence drawn in the notes is right. The openings "first block of type B coupled, second block uncoupled, d_8 = 11" do not exist if dim(U+JU+tU) = 5.

## 7. What still rests on quoted facts

[SP]: lem:min, lem:sep, lem:growth, lem:end, lem:opening, lem:six, lem:onestep, lem:two, lem:reflection (read, used as stated). Proposition 1 also uses the lemma "h != 0 implies dim hat-F_5 >= 6" (reread here; checked before in `../order12/`).
Not checked: the statements of the notes on X/Y, on the support of u, on order 14, and the enumerations and counts quoted from `order16_30` and `order16_30b`.

## 8. Errors made during this check

The first versions of `ends.cpp` had three errors: copies of earlier stages were counted as new stages, the loop over the stages continued after a success, and entries of A above the diagonal were read outside the array. They produced false "stages 10 of order 7". The final version tests every stage against the definition; an earlier build of it was also run with the address and undefined-behavior sanitizers. All logs are from the final version.
The first version of `eqE.py` listed functionals that cannot come from rows; they are now counted separately.

## 9. Programs (laptop, one core, each run about 1 minute or less)

    python3 hand.py                                             logs/hand.log        1 s
    python3 eqE.py P            (P = 17, 19, 23, 31)            logs/eqE.log         P = 17: 3 s; all four: under 100 s
    clang++ -O2 -std=c++17 ends.cpp -o ends                     (build outside the repository)
    ./ends 31 2 50 DUMP31;  ./ends 19 3 50 DUMP19;  ./ends 43 4 55 DUMP43;  GAMMA=1 ./ends 19 5 30        logs/ends_*.log
    python3 words.py DUMP31 DUMP19 DUMP43                       logs/words.log       a few seconds
    python3 dims.py 10 FILES                                    logs/dims_*.log      a few seconds
