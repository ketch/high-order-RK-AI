# Independent check of `cgpt/right-cut-proof-A.md`: F(1,8,11), and with (B), Sp_0(9,12) = ∅

Proof checker, 2026-12-04. The standards and labels are those of `CHECK_B.md`:
- [proved]: I re-derived the step.
- [checked exactly]: sympy, with Gröbner bases over Q.
- [checked numerically].
- [source].
- [not checked].

## Notation

- (p,s) = (8,11). The weight is ω = (1-t)^n/n!. When the factor 1/n! is absorbed, L(f) = ∫(1-t)^n f.
- δ = A^Tb - (1-C)b/(n+1).
- H_j = L(J^j h) and G_j = L(J^j g).
- "Vanishes through stage k" means the stage vector is zero on stages 2..k.
- U_k(δ) is the δ-orbit of HAND.md Sec. 1. D_k is the defect space of Lemma Rank.

## Scripts (mine, in `analysis/proof/check/`)

- `check_A.py` (exact, about 5 s). It contains:
  - the orthogonal quadratic (2) and the 2:1 root condition;
  - the h-forms for each (5,5) moment support;
  - the formula for Jh;
  - the monomial exclusions, with n symbolic;
  - an independent rebuild of the Sec. 4 elimination, for n = 0..4. A one-line driver over the same code
    covered n = 5..12.
- `check_A_num.py` (numerical). It tests the steps that do not depend on c_11, on the 72 numerical points
  of Sp_n(8,11), n = 0, 1.

I also reran the manager's `rightcut_A_groebner.py`: all 12 bases are {1}. No workstation jobs were run.

## Verdict

**The proof is correct. I found no errors and no gaps** [proved]. Every point of Sp_1(8,11) has c_11 = 1.

Together with (B) (`CHECK_B.md`), this gives **Sp_0(9,12) = ∅**.
- A point of Sp_0(9,12) has c_12 = 1 by (B).
- Its peeled point b^TA lies in Sp_1(8,11), so c_11 = 1.
- Lemma 1, applied with c_11 = c_12 = 1 (Butcher's Lemma 6), then gives a point of Sp_1(8,10). That set
  is empty by Butcher (1985).

So **an explicit RK method of order 9 needs at least 13 stages**. This holds over C, given the inputs below.

Inputs:
- Butcher (1985): Sp_n(8,10) = ∅ for integer n [source].
- Lemmas 0, 1, Red, Rank and W [proved].
- NOTES Sec. 8 at r = 5 and r = 6, characteristic 0 [proved, re-derived earlier].
- The five-weight necessity for (1-t)^ν W_2 [proved earlier, `CHECK_RED_RANK.md` item 4 together with
  Sec. 8 at r = 5].
- The A' tail lemmas [proved, `CHECK_RIGHTCUT.md`].
- The (B) tail [proved, `CHECK_B.md`].
- Sp_N(6,6) = ∅ and F(N,6,7) for every real N > -1 [proved, see item 5].
- The Sec. 4 Gröbner computation [checked exactly].

**General n.** Only Sec. 4 sets n = 1. Secs. 1-3 hold for every integer n >= 0. My independent rebuild of
Sec. 4 gives {1} for all 12 systems for every n = 0, 1, ..., 12. So F(n,8,11) holds for 0 <= n <= 12 (n = 0 is consistent with the 72 numerical Sp_0(8,11) and Sp_1(8,11) points, which all have c_11 = 1), and
hence Sp_n(9,12) = ∅ for 0 <= n <= 11 [checked exactly].

A proof for all n would need either the elimination with n symbolic (for example over Q(n), tracking the
finitely many special n) or a hand argument. That is [not done].

## Step by step

### (1) Setup and the left weight at order five [proved]

**Reductions.** A reducible point, or one with b_11 = 0, gives a point of Sp_n(8,10), which is empty for
integer n. So the point is irreducible, b_11 ≠ 0, and δ_11 = -(1-c_11)b_11/(n+1) ≠ 0.

**The left weight.**
- Lemma Rank applies with k = 3, j = 6, since 8-3 >= 11-6.
- R = (1-t)^n P_3 has dimension 4. The moment map is injective on R, since 3 <= p-k-2 = 3.
- If ρ(K) = 0, then dim D_3 <= 2.
- On the other hand, U_3(δ) ⊆ D_3 and dim U_3(δ) >= 3, by the orbit corollary (k = 3 <= p-1-1 = 6).
- So there is a nonzero r = (1-t)^n p, deg p <= 3, carried on the irreducible block of stages 1..5 at
  order 5. ✓

### (2) Claim (1): H_3 = H_4 = 0 [proved]

Here v is a combination of right words of length <= 2 vanishing through stage 6, so v lives on stages
7..11. H_j = b^T A^j v for j <= 4. The word budgets match those of the (B) tail:
- δ ⊥ wv for |w| <= 3 (1 + 3 + 2 <= 6);
- the forms C e_i need r + i <= 2;
- the pairings need i + j <= 3.

**Case H_4 ≠ 0.**
- H_4 = b_11 a_{11,10} a_{10,9} a_{98} a_{87} v_7 ≠ 0 gives a triangular basis of stages 7..11.
- The sub-case H_3 H_4 ≠ 0 is excluded by the (B) ratio argument.
- In the sub-case H_3 = 0:
  - j = 3 gives θ = -n-4.
  - If c_7 ≠ 1, then j = 2, 1, 0 give H_2 = H_1 = H_0 = 0 in turn.
  - If c_7 = 1, then j = 1 gives H_2 = 0 and j = 0 gives H_1 = 0.
- So H_1 = H_2 = H_3 = 0. Then h/t is orthogonal to P_2 for t(1-t)^{n+1} dt, so h = 0. ✓

**Case H_4 = 0, a_{11,10} ≠ 0.**
- A³v lives on stage 11.
- c_11 H_3 = b^T C A³ v = L(tJ³h) = H_3 - (n+1)H_4 = H_3, with word length 6.
- So H_3 = 0. ✓

**Case H_4 = 0, a_{11,10} = 0, H_3 ≠ 0.**
- The three-edge paths from v avoiding the edge 10→11 are (7,8,9,10) and (7,8,9,11).
- Inserting C gives c_7 H_3, c_8 H_3 and c_9 H_3. The exact values are H_3 - (n+k)H_4 = H_3, for
  k = 4, 3, 2, with word length 6.
- So c_7 = c_8 = c_9 = 1.
- b^TA vanishes at stages 10 and 11, and (I-C) kills stages 7..9. So b^TA(I-C) lives on stages 1..6. Its
  weight is (1-t)J*ω, which is proportional to the Sp_{n+2} weight, at order 6.
- This gives a point of Sp_{n+2}(6,6), which is empty (see item 5). ✓

**The orthogonal quadratic (2).**
- From H_3 = H_4 = 0, h/t ⊥ P_1 for t(1-t)^m dt, with m = n+3. So h/t is proportional to (2), which I
  checked to be orthogonal.
- All three coefficients of (2) are nonzero.

**The left weight r against h.**
- The supports of r and of v, Av, Cv are disjoint, and the budget is 3 + 3 = 6. So r annihilates h, th
  and Jh.
- The possible moment supports of r are ⊆ {1,2}, ⊆ {1,4}, or geometric with x ≠ 0. This is the complete
  char-0 (5,5) list, since {4} ⊂ {1,4}.
- Sparse supports force h = t³ or h = t². Both are impossible, because (2) has all three coefficients
  nonzero.
- In the geometric case, h ∝ t(t-x)(t-x/2). A 2:1 root ratio in (2) forces m = -1 (checked), which is
  impossible.

So (3) holds. ✓

### (3) Sec. 2 [proved]

**The right combination v.**
- It vanishes through stage 5 and has h ≠ 0, by the A' Step 1 argument (Lemma W on the block of stages
  1..3).
- v_6 ≠ 0 by (3).

**The row space S of the 7 left words of length <= 2, on stages 2..11.**
- *Injective on stages 7..11.* A row combination vanishing on 7..11 carries a weight in (1-t)^n P_2 at
  (6,6). An irreducible (6,6) block carries none, because the Sec. 8 supports would need three zero moments
  of a quadratic. So its weight is zero. By Remark (iii) (6 <= 6), it is zero on stages 2..6.
- *Dimension exactly 5.* The weight is a function of the row: two combinations with equal rows have
  weights with equal moments m1..m5, and injectivity holds since 2 <= 4. The map onto (1-t)^n P_2 is
  surjective. So dim S = 3 + dim D_2. Also dim D_2 >= dim U_2(δ) >= 2. Hence dim S >= 5, and with
  injectivity, dim S = 5.

**The row u.**
- The unique u with u_7 = 1 and u_{8:11} = 0 exists.
- q ≠ 0:
  - A dependence among c, Ac, Cc on stages 2..6 vanishes through stage 6. By (3) it then has h = 0, so it
    is proportional to Ac - Cc/2. Its stage-2 entry is -c_2²/2 ≠ 0, a contradiction.
  - So the right chain on the irreducible 7-stage prefix has dimension 1, 3, >= 4, >= 5, 6 at lengths
    0..4.
  - A zero-weight u ⊥ wc (|w| <= 4) would then vanish on stages 2..7, contradicting u_7 = 1. ✓

**Commutator identity and (4).**
- tJ - Jt = J². The total word length is 2 + 2 + 2 = 6.
- u^TA²v = 0 holds literally, since A²v lives on stages 8..11.
- u^TCAv = c_7 a_76 v_6 and u^TACv = a_76 c_6 v_6.
- Hence (c_7 - c_6) a_76 v_6 = 0, which is (4). ✓

**Case a_76 = 0.**
- u^TA lives on stages 1..5 and carries J*((1-t)^n q), a nonzero element of (1-t)^{n+1} P_2, at order 5
  (budget 3 + 3).
- So h is t³, t², or t(t-x)(t-x/2), with x a root of P_{n+1}. Those roots are real: P_{n+1} is the
  orthogonal cubic for t(1-t)^{n+1} (`CHECK_RIGHTCUT.md`).
- Av lives on stages 8..11 and has polynomial Jh. Jh ∈ {t⁴/4, t³/3, t²(t-x)²/4} (checked), so Jh >= 0 and
  Jh ≢ 0.
- So L(J^j Jh) > 0. In particular H'_2 H'_3 ≠ 0, where H'_j := L(J^j Jh) are the tail quantities of the
  new vector Av.
- The A' tail lemma transfers exactly:
  - The right length is 3 and p - 2 = 6, the same slack as in A'.
  - δ ⊥ w(Av) for |w| <= 2, with length 5.
  - The pairings have length <= 6.
- It gives Cv' = c_8 v', where v' := Av, and then L((t-c_8) Jh z) = 0 for z ∈ P_2.
- z = t - c̄_8 contradicts positivity. ✓

So a_76 ≠ 0 and c_6 = c_7 = y.

### (4) Sec. 3 [proved]

**Supports and (5).**
- u^T(C-yI) lives on stages 1..5, since c_6 = c_7 = y.
- (C-yI)v lives on stages 8..11.
- The weight is (1-t)^n p with p = (t-y)q. The polynomial is g = (t-y)h.
- (5) holds:
  - p(y) = 0 by construction.
  - L(q J²h) = u^T A² v = 0, with budget 6.

**Tail table.** It is exhaustive, by these cases:
- G_3 ≠ 0. Rows 1 and 2.
  - Row 1: the A' tail with v' := (C-yI)v. The right length is 3, and the slack is the same.
  - Row 2: the recurrences at j = 0, 1, 2 give θ = -n-3. If G_1 ≠ 0, then c_8 = 1 and θ = -n-1, which is
    incompatible.
- G_3 = 0 and G_2 = 0. The row-3 system.
- G_3 = 0, G_2 ≠ 0 and a_{11,10} ≠ 0. Impossible: the last-stage argument gives (1-c_11)G_2 = 0, with
  length 6.
- G_3 = 0, G_2 ≠ 0 and a_{11,10} = 0. The paths are (8,9,10) and (8,9,11). Inserting C gives
  c_8 = c_9 = 1, with lengths 6. Then b^TA(I-C) lives on stages 1..7, giving a point of Sp_{n+2}(6,7).
  - That point is irreducible (it is a leading block of an irreducible tableau).
  - Lemma Rank (k = 1, j = 2) together with "no (1-t)^ν W_1 weight at (5,5)" gives D(1) on stages 2..7.
  - If its stage-7 weight vanished, it would give a point of Sp_{n+2}(6,6), which is empty.
  - So c_7 = y = 1.

  This uses only characteristic-0 inputs, valid for every real N = n+2 > -1, not only integers. It is
  also Butcher 1965 Lemma 12 for integer N.

**Monomials.** I checked these with n symbolic.
- G_j = 0 if and only if y = (d+1)/(n+d+j+2), and these values are distinct. So rows 2 and 3 are
  impossible.
- Row 4 with y = 1 gives G_3 ≠ 0.
- Row 1 fails by positivity with z = (t-c̄_8)(t-ȳ). ✓

**The three families.** The h-space for each (5,5) support is:

| support | h |
|---|---|
| geometric | ∝ t(t-x)(2t-x) |
| {4} | span{t, t²} |
| {1} | span{t², t³} |
| {1,2} | t³ |
| {2} | t³ |
| {1,4} | t² |

- So, apart from monomials, h is one of t(t-x)(2t-x), t(t-x) or t²(t-x).
- The moments determine p, by injectivity on (1-t)^n P_3. The conditions are homogeneous in p and in h
  separately, so only x and y remain.
- The list is complete.

### (5) Supporting emptiness facts [proved]

**Sp_N(6,6) = ∅ for real N > -1, in characteristic 0.**
- An irreducible (6,6) point has moment support ⊆ {1,2} or {1,5} (Sec. 8 item 5). The weight (1-t)^N has
  all moments positive, so no irreducible point exists.
- A reducible point gives, by Lemma Red, a point of G(ω;6,5). By Lemma W, an irreducible 5-stage tableau
  at order 6 carries only weights with zero moments, so G(ω;6,5) has no irreducible point.
- Repeating the reduction ends at G(ω;6,1), which is empty.

**F(N,6,7).** As in item 4, row 4.

### (6) The Sec. 4 code [checked exactly]

It encodes exactly the conditions above:
- n = 1: L(t^k) = 1/((k+1)(k+2)) is ∫(1-t)t^k.
- The moment matrix is m_{i+1} = Σ_j p_j L(t^{i+1+j}).
- q = (p - p(y))/(t-y) is an exact division by a monic polynomial in t.
- The common conditions are [p(y), L(qJ²h)]. J is the zero-constant primitive, which equals ∫_0^t for
  polynomials.
- Row 1 uses the three 2×2 minors of [[I_0,I_1,I_2],[I_1,I_2,I_3]], where I_j = L(t^j g). These are
  consequences of I_{j+1} = c_8 I_j (j = 0, 1, 2), which says (t-c_8)g ⊥ P_2.
- H_j = L((1-t)^j g) = ∫(1-t)^{1+j} g, which is (1+j)! G_j. So it has the same zeros.
- Row 4 is [G_3, y-1]. The alternative "G_2 = G_3 = 0" is the row-3 system.
- There are no divisions by x, y or tableau quantities. The matrix inverse is of a rational constant
  matrix.

**My rebuild** (`check_A.py` (e)) is independent:
- L_n is computed by exact integration.
- G_j = L_n(J^j g) is computed directly.
- p is obtained by solving the moment equations.
- Row 1 uses an explicit unknown c_8 instead of the minors.
- The geometric moments are written as (x, x², x³, x⁴).

All 12 bases are {1} for every n = 0..12.

## Numerical tests (`check_A_num.py`) [checked numerically]

On the 72 numerical points of Sp_n(8,11) (n = 0, 1; all have c_11 = 1, so the c_11 ≠ 1 steps cannot be
tested):
- All are irreducible.
- The row space of the 7 left words of length <= 2 restricts injectively to stages 7..11. Here dim S = 4,
  because δ = 0 when c_11 = 1.
- Right combinations of length <= 2 vanishing through stage 5 with h ≠ 0 exist: the space has dimension 3,
  and its h's span one line.

The identities themselves are exact and are checked symbolically above.

## Not checked

- Butcher (1985) line by line (see `CHECK_RED_RANK.md`).
- F(n,8,11) for n > 12. The proof for all n needs a symbolic-n elimination or a hand argument.
