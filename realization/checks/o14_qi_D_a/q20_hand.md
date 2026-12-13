# Q20 by hand: the two prefix polynomials, the A1 join row, the generic-valuation identity, the Sylvester corank

Sources read: `cgpt/order14-24/interior/end_checks/README.md` ("One univariate opposite-prefix test for the remaining
components", "Removing the rank-three Hankel factor"), `interior/last_pair/README.md` ("A1. Degree on the curve of
shapes", "A1. Orders on the coordinate boundary"), `interior/README.md` ("Branch 2"). Quoted, as stated there and
checked twice elsewhere ([Q], parent README Sections 1-7): the cut dimensions, the row spaces R_6(9), the
stage-seven and stage-nine row identities, the definition of genuine F2 (c_10 = c_11 = G), the support statement
for T'_6(13) and T_7(11) in A1, rank six of Q(f).

Notation. Physical nodes c (stage 4), Y (stage 6), X (stage 9) of a II-beta opening, G the double node at stages 10
and 11; S_j (j = 1..7) the moments of the stage-eleven row (the row supported on stages 1..11 that annihilates the
six columns of Q(f)); H_j = S_{j+1} - G S_j (j = 1..6).

## 1. The two univariate equations (degrees 7 and 12) [P, given the quoted row facts]

1. H is the moment vector of a stage-nine row. Multiplying the stage-eleven row by C - G kills its entries at
   stages 10 and 11 (both have node G in genuine F2), so the product is supported on stages 1..9 and its moments are
   S_{j+1} - G S_j. The quoted row space at stage 9 is one-dimensional, so H is a multiple of the stage-nine
   functional N. (Only "is a multiple" is used, including the multiple 0.)
2. Multiplying the stage-nine row by C - X gives a stage-seven row, whose II moments are proportional to
   Y^j - alpha c^j (quoted; the normalized form k^j - k^3(6k^2-15k+10) of interior/README.md with k = Y/c). These
   satisfy the recurrence of (t - c)(t - Y). Hence for j = 1..3:
   (shift - c)(shift - Y)(shift - X) applied to H vanishes, i.e. the coefficient vector of (t-c)(t-Y)(t-X) is in
   the kernel of the 3 x 4 Hankel matrix (H_{1+i+j}), i = 0..2, j = 0..3, which uses H_1..H_6 (S_1..S_7).
3. The signed 3 x 3 cofactors of that Hankel matrix are the coefficients P_0..P_3 of a cubic P_G(t). If the matrix
   has rank three, P_G is proportional to (t-c)(t-Y)(t-X) (a rank-three 3 x 4 matrix has a one-dimensional kernel,
   spanned by the cofactor vector). If the rank is below three, all P_i vanish and the three equations below hold
   trivially. Either way, with h = t (t - c/2) P_G(t):
   - if P_G is proportional to (t-c)(t-Y)(t-X), then h is proportional to (t - X) t (t - c)(t - c/2)(t - Y), the
     II-beta member of U_5(9) (quoted opening);
   - Jh vanishes through stage 10 and J^2 h through stage 11 (strict lower triangularity of A applied to a column
     vanishing through 9), so S(J^2 h) = 0 and H(Jh) = 0 (S is supported on 1..11, H on 1..9).
4. Write h = t^2 P_G - (c/2) t P_G. With D = 2 S(J^2(t^2 P_G)), E = S(J^2(t P_G)), U = 2 H(J(t^2 P_G)),
   V = H(J(t P_G)): S(J^2 h) = (D - cE)/2 and H(Jh) = (U - cV)/2, so D = cE and U = cV. Also P_G(c) = 0. Hence
   - DV - EU = cEV - EcV = 0;
   - P_G^h(D, E) = sum_i P_i D^i E^(3-i) = E^3 P_G(c) = 0;
   - P_G^h(U, V) = V^3 P_G(c) = 0.
   No division by E, V or a node difference is used, and all three hold also when P_G = 0.
5. Degrees in G (S is fixed): H_j has degree 1, the 3 x 3 cofactors P_i degree <= 3, D, E degree <= 3 (linear in
   the P_i), U, V degree <= 4 (H times P). So DV - EU has degree <= 7 and P_G^h(D,E) degree <= 3 + 3*3 = 12
   (P_G^h(U,V): <= 15). These are the prescribed degrees of the README.
6. Use in the proof: at the 1,728 simple triples the two polynomials have their full degrees 7 and 12 and gcd one
   in the residue field; then the homogeneous resultant at degrees (7,12) is a unit, so no G (finite or not)
   satisfies both in characteristic zero. Only necessity (items 1-4) is used; neither the Hankel test nor H != 0 is
   needed for this direction.

Verdict: the necessity of both polynomials and the degree bounds 7, 12 (and 15) are re-derived [P], given the quoted
row facts.

## 2. The A1 join row S'_j = B(Jf, t'^j) [P, given the quoted support statement]

At the left end the six columns of Q(f) are independent (rank six, assumed in the chart) and lie in T_7(11); a
functional on V_7 that kills all six is unique up to scale (seven coordinates, rank six), so it is the stage-eleven
moment vector S. In A1 the opposite line T'_6(13) is spanned by the reflected Jg (quoted, interior/README.md
"Branch 2"), and T'_6(13) and T_7(11) have disjoint physical support, so B(p, Jg) = 0 for every column p of Q(f).
The functional t^j -> B(t^j, Jg) is nonzero (the pairing of V_7 with the nonzero Jg is nondegenerate: Jg has degree
<= 6 and B restricted to V_7 x V'_7 is the nonsingular beta-integral Gram matrix). Hence S_j is proportional to
B(t^j, Jg). Interchanging the two ends gives S'_j proportional to B(Jf, t'^j) for the right end. Verdict: correct
[P].

## 3. Generic-valuation identity for d_I [P]

Let N be the normalization of C, L the line bundle pulled back from O(1) by v = (v_1, ..., v_5) after removing the
common base divisor of all five coordinates, so deg L = 123 and min_i w_i(P) = 0 at every P (w_i = ord_P v_i in a
local trivialization). For a nonempty I the sections v_i (i in I) have base divisor B_I = sum_P min_{i in I} w_i(P) P,
and the morphism they define after removing B_I has degree deg L - deg B_I. With a transcendental z, the section
sum_j z^(j-1) v_{i_j} has order exactly min_{i in I} w_i at every P (the initial coefficients are multiplied by
distinct powers of z, which are linearly independent over the residue field), so its divisor is B_I plus a moving
part of degree d_I; this is what the projected norm counts after removing its k-content. Hence
b_I := 123 - d_I = sum_P min_{i in I} w_i(P) [P]. With m_I = #{(P, l) : l >= 1, {i : w_i(P) >= l} = I},
min_{i in I} w_i(P) = #{l >= 1 : {i : w_i(P) >= l} contains I}, so b_I = sum_{J containing I} m_J, and the m_I
follow by inclusion-exclusion from the largest sets down [P]. Verdict: correct.

## 4. Sylvester corank argument [P]

At a point P of N with rank six (the seven raw cofactors are not all zero at P), a constant projective change of the
scale coordinate moves infinity off the roots of the special fibre and makes the leading coefficient a unit; the
homogeneous discriminant changes by a nonzero constant (it is an SL_2-invariant of the binary sextic, scaled by
det^30 under GL_2) and by the tenth power of the unit used to normalize. Let O be the local ring of N at P (a DVR)
and S the 11 x 11 Sylvester matrix of the monic sextic and its derivative over O. Over the residue field, the
corank of S equals deg gcd(Phi, Phi') (standard for polynomials with nonvanishing leading coefficient), which is at
least the number of distinct repeated roots. By the Smith form over the DVR, ord_P det S >= corank of the reduction.
Since both outer coordinates v_1, v_5 are units at an admissible P, D_* = D/(v_1^10 v_5^5) has the same order. So
every distinct repeated scale at an admissible point consumes at least one unit of the degree 5,535. Verdict:
correct.

## 5. The identity u_1 = -56(6 Phi - c Phi') [X]

The first row of the inverse of the 6 x 6 pairing matrix (B(x^j, x'^i)) is (-336, 7560, -50400, 138600, -166320,
72072) = (-56 (7-j) K_j), computed exactly (`code/jl/branch2.jl`, PINV; the assertion u_1 = 0 at every residue
repeated scale in all runs is a consequence). With psi_j = M_j c^(j-1): u_1 = -56 sum_j (7-j) K_j M_j c^(j-1) =
-56 (6 Phi(c) - c Phi'(c)). Since Jg has zero linear coefficient, Phi(c) = 0 and c != 0 force Phi'(c) = 0.
