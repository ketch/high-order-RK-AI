# Shortening the proof for order 14 on 24 stages

Review of the proposed write-up, 14 December 2026. These changes are proposals for independent review. The previous proof and its check records remain unchanged.

## A1 with neither endpoint (branch 2)

Keep the degree-123 computation for the full projective shape map in [the last-pair argument](../interior/last_pair/README.md) and the short universal divisibility argument there. On the normalization use a primitive local representative $v$ of the shape. Write $m_i$ for the signed maximal cofactors of $Q_2(v)$, $0\le i\le6$, and let

$$
\Phi(c)=\sum_{i=0}^6 K_{i+1}m_i c^i,\qquad
D_*=\frac{\operatorname{disc}(\Phi)}{v_1^{10}v_5^5}.
$$

The degree budget is $45\cdot123=5535$. An admissible shape has both outer coordinates nonzero, rank six and a repeated nonzero scale. The simple points below also witness that the discriminant is not identically zero.

### Local orders in one pass

Let $h_i$ be the height at $i$ of the lower convex hull of the points $(j,\nu(m_j))$. All $K_{j+1}$ are nonzero constants. In increasing order the root valuations are $r_j=h_{6-j}-h_{7-j}$ for $1\le j\le6$. The discriminant product and $\nu(\alpha_i-\alpha_j)\ge\min(r_i,r_j)$ give

$$
\nu(\operatorname{disc}\Phi)\ \ge\
10h_6+2\sum_{j=1}^5(6-j)r_j
=2\sum_{i=1}^5 h_i.
$$

Subtract $10\nu(v_1)+5\nu(v_5)$ to bound $\nu(D_*)$. Use the [Q19 independent branch computations](../../../realization/checks/o14_qi_Q19_b/NOTES.md) for the orders of the coordinates and cofactors at the listed places. The bound agrees with every recorded order. Count the residue degree of each place once. The valuations already use a local uniformizer.

| First applicable reason for exclusion | Geometric places contributing | Order contribution |
|---|---:|---:|
| Outer coordinate vanishes | 100 | 2711 |
| All cofactors vanish with outer coordinates units | 26 | 600 |
| Remaining positive orders at the forbidden opening $k=1$ | 8 | 16 |
| Separate degree-48 rank-loss orbit | 48 | at least 480 |
| Simple points failing the opposite prefix | 1728 | at least 1728 |
| Total | | **at least 5535** |

The first three groups are disjoint by construction. The degree-48 orbit is separate by its base degree and has order at least ten per point by homogeneity in the cofactors. The simple layer has full rank, unit outer coordinates and admissible opening guards. Thus the counted local branches suffice. No completeness assertion about the expansion of a fixed fibre is needed. This replaces the 26 subset projections, the coordinate flags and their Möbius inversion, the extra-order bookkeeping, and the separate whole-fibre exclusion for this count. Retain the proof that the local expansions give distinct places and that the computed orders lie within precision.

### Lift the 1728 points directly

Use the previous projection as a way of producing residues. In the reduced algebra of degree 1728 at $p=65537$, check the equations $C=\Phi=\Phi_c=0$ and the unit

$$
\det\frac{\partial(C,\Phi,\Phi_c)}{\partial(k,x,c)}
=(C_k\Phi_x-C_x\Phi_k)\Phi_{cc}.
$$

The primitive chart normal differs from the raw one by a unit at these points. Multivariate Hensel gives distinct lifts with distinct base residues. Check the two extreme scale coefficients, $C_x$, the opening guards and the outer coordinates are units. The gcd of the sextic and its derivative has degree one in the residue algebra. Thus no second repeated scale can occur at the same lifted shape, by preservation of degree and the gcd bound under reduction. The two opposite-prefix equations have full degrees 7 and 12 and gcd one there, excluding any partner. This proof needs no upper bound on the degree of the large projected resultant. Keep the end reductions that make these equations necessary.

## Nine B–B pairs

Order the sources Iα, Iβ, IIα, IIβ and choose the earlier end by reflection. The first three sources cover four, three and two pairs respectively. Give one proposition for the [round-five](../round5.md) and [round-six](../bb/round6/README.md) identities. In coordinates $(a,b)$ these have the form $\tau U=H(a)C_b$ on the moving curve. For Iα use $(a,b)=(D,T)$, and otherwise use $(a,b)=(X,D)$ or $(k,D)$.

Retain generic uniqueness of scale, the guarded source coverage and the exceptional/critical-fibre checks. For a nonconstant scale a generic scale fibre avoids the finitely many exceptional points and is isolated in the admissible chart. The plane normalization is generically one-to-one there. Thus for scale equations of bidegrees $(r,s),(u,v)$ at fixed scale, the isolated-intersection bound on $\mathbb P^1\times\mathbb P^1$ gives $\deg c\le rv+su$. A constant scale has degree zero.

| Source | Bidegrees | $\deg c$ at most | $d_f$ at most | $d_{cT}$ at most |
|---|---|---:|---:|---:|
| Iα | (4,3), (6,4) | 34 | 278 | 70 |
| Iβ, IIα | (13,6), (18,9) | 225 | 1827 | 675 |

Here $d_f$ is the degree of the projective moment vector. After common scaling the powers of $c$ run from zero to five. For Iα clear $D^2T^2$ from the six moments, giving bidegree at most $(2,2)$. For Iβ and IIα the primitive moments and the pair defining $T$ have bounds $(8,3)$ and $(5,2)$. The coordinate-function degrees $(d_a,d_b)$ are $(18,36)$ and $(54,90)$ respectively.

Use the [round-nine determinant lemma](../bb/round9/README.md) for all three sources. Its local argument uses the same six moment rows, the generic rank and pairing assertions and the adjugate estimate. The round-six plane-membership proof applies uniformly. With $\deg_b U\le d_a-1$ the bounds are

$$
\deg\tau\le 3(6d_f+d_{cT}),\qquad
\deg_\infty(\tau U-H C_b)
\le 3(6d_f+d_{cT})+d_a\max(\deg_a U,\deg H+d_b)+d_b(d_a-1).
$$

| Source | Trace bound | Residual bound | Zeros from accepted rational fibres |
|---|---:|---:|---:|
| Iα | 5214 | 14412 | 21528 |
| Iβ | 34911 | 174735 | 209304 |
| IIα | 34911 | 171063 | 205524 |

This removes the need for the exact degree-72 result and the earlier alternative global trace bounds. Retain the proof that the identity specializes at physical points and the exclusions over each remaining header factor, including both reflected assignments.

## IIβ with IIβ

Use the [round-ten principal divisor inequality](../bb/round10/README.md) to obtain $\deg\tau\le3\cdot4883+108=14757$. Keep generic nonvanishing, coverage, all exceptional corrections and the proof that the excluded zeros are disjoint. The earlier generic witness or a nonzero local evaluation suffices for nonvanishing. The independent identification of 4883 ordinary poles is an optional control.

Use the round-ten Newton calculations for zeros and poles together. Their positive contributions sum to 397. This combines 88 from round seven with 309 from round eight. The 32 origin branches contribute 64 separately. The lower count is therefore

$$
13829+(419+48)+64+397=14757.
$$

Use the [round-seven lifts and zero-scale arguments](../bb/round7/README.md) and the [round-eight curve and origin proof](../bb/round8/README.md) for the other terms. Avoid double-counting earlier versions of the Newton groups.

## Direct invertibility of the derivative pairing

Use the notation of [Section 9](../README.md). Let $L,L'$ denote the actual node actions on the two planes before solving for them by matrix inversion. Write $\mathcal H(a,d)=B(a',d)-\kappa a'(0)d'(0)$. If this pairing is singular, take nonzero left and right null vectors $a,d$. By bilinearity the four-entry identity gives

$$
\mathcal H(a,d)-\mathcal H(La,d)-\mathcal H(a,L'd)
=-\kappa a'(0)d'(0).
$$

By reflection suppose $a'(0)=0$. Then $a'\in V_6$ annihilates $U'$ and $JU'$, hence belongs to $U$. For every $g\in U'$ the opposite node identity gives $B(a,tg')=\mathcal H(a,L'g)=0$. Integration by parts gives

$$
B(ta',g)=B(a',g)-B(a,tg')-B(a,g)=0,\qquad
B(ta',Jg)=B(a,(1-t)g-Jg)=0.
$$

The last equality uses the mutual moments. Hence $ta'\in U=\langle a,a'\rangle$. In $ta'=\alpha a+\beta a'$ the lowest power forces $\beta=0$, making $a$ a monomial. This contradicts the consecutive-monomial argument of Section 9. This proves invertibility directly. Retain any separate nonzero derivative and spectral disjointness requirements in subsequent guards.

## Organization

1. Introduction and theorem.
2. Tight cuts and classification. Use the [corrected order of the gamma reduction and shorter case for dimension four](../../../realization/checks/o14_qi_A_a/CHECK.md).
3. Central blocks, mixed exclusion and invariant-line argument.
4. A–A ranks and endpoint cases. Retain the finite-shape exclusions needed for the saturation guards. Go directly to [the exact branch-1 membership certificate](../../../realization/one_more/order14_24_branches/NOTES.md), omitting the preliminary degree-5418 projection.
5. Remaining A–A curves. Share the central curve and norm construction among the three A2 combinations. Independent columns already imply $w(1-w)\ne0$, so the endpoint proof for the stronger double-quartic ideal is unnecessary for the theorem.
6. B–B trace construction and nine inverse-trace exclusions.
7. Final IIβ divisor calculation.
8. Short verification statement. Put the audit history, control runs and reproduction index in a supplement.

## Replay and scope

Run `python3 check.py` in this directory with assertions enabled, SymPy, a C compiler, pkg-config and FLINT 3. See [check.py](check.py) and [check.log](check.log). The script regenerates the modular A1 projection and directly checks the triples, their Jacobians and the opposite prefix. It rebuilds the scale polynomial bidegrees and checks the bound arithmetic. It reads the existing Q19 branch logs and the round-ten Newton log for the two local sums. It does not regenerate these jets, repeat the workstation fibre verifications, or independently verify all earlier inputs.
