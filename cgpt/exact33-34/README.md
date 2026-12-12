# Exact tableaux for the project's 122-stage order-33 and 131-stage order-34 methods

**[P, I] Each of the five archived numerical tableaux has a nearby explicit real algebraic tableau of exactly the stated classical order on general nonlinear systems.** Each link in the table gives all coefficients, with 150 significant digits, in the original stage order. Its exact values are specified by the rational gauges, isolated real roots, and coefficient formulas below. For an exact coefficient \(u\) and decimal \(v\), the error columns bound \(|u-v|/\max(1,|v|)\) at every position of \(A\) and \(b\). The two columns refer to the original project file and the new export, respectively.

| Order | Stages | Archive member and new coefficients | Error vs. archive | Error vs. new export | Normalized next bush, approximately |
|---:|---:|---|---:|---:|---:|
| 33 | 122 | [A33t, line 1](../../search/solutions/s122_p33_exactA33t_1.txt) | \(<10^{-83}\) | \(<10^{-133}\) | \(+4.65465792\times10^{-13}\) |
| 33 | 122 | [A33t, line 2](../../search/solutions/s122_p33_exactA33t_2.txt) | \(<10^{-83}\) | \(<10^{-133}\) | \(+4.62491614\times10^{-13}\) |
| 33 | 122 | [A33u, line 1](../../search/solutions/s122_p33_exactA33u_1.txt) | \(<10^{-84}\) | \(<10^{-132}\) | \(-1.02749634\times10^{-13}\) |
| 34 | 131 | [B34a, line 1](../../search/solutions/s131_p34_exactB34a_1.txt) | \(<10^{-65}\) | \(<10^{-149}\) | \(+1.43385672\times10^{-16}\) |
| 34 | 131 | [B34a, line 59](../../search/solutions/s131_p34_exactB34a_59.txt) | \(<10^{-65}\) | \(<10^{-149}\) | \(-9.13883262\times10^{-16}\) |

[X] The archived decimal weights themselves have nonzero rational residuals in \(\sum b_i=1\). The root specifications select a nearby exact member for each. The original search had free parameters. Uniqueness here is on the recorded slice in its isolating box. The five members can already be distinguished by \(a_{21}\), approximately 0.1013913755, 0.1013944702, 0.1028364334, 0.4805723179 and 0.4787968955 in table order. [Original order-33 data](../../realization/explicit33/NOTES.md) · [Original order-34 data](../../realization/explicit34/NOTES.md)

## Exact coefficient specification

[P, I] Use the following two roots in order for each file. All indices in the certificate JSON are zero-based.

| Archive identifiers | Predictor root | Correction root | Stages in the two blocks |
|---|---|---|---|
| A33t_1, A33t_2 | k16T1 | A33t_1 or A33t_2 | 68 + 54 |
| A33u_1 | k16T2 | A33u_1 | 68 + 54 |
| B34a_1, B34a_59 | k17T1 | B34a_1 or B34a_59 | 76 + 55 |

1. For each identifier use its `-chart.json` and `-box.json` in the [certificates directory](certificates). Set the coordinates outside `ids` to the exact decimal rationals in `fixed`. For the active coordinates, take the common real zero of the specified equations inside the product of the recorded `box` enclosures, in the order of `ids`. A pair of strings denotes midpoint and radius. The rectangular minors and the omitted scalar equations are explicitly indexed in the chart. For the predictor, the chart also gives the exact rational coefficients of its top stages in the older rows. The predictor indices and equations are enumerated by [predict.py](predict.py). The correction indices start with \(d,a,x_1,\ldots,x_I\) and continue with each stage node and moment vector in stage order. [Correction equations](../../realization/certify30/cert2.py)
2. Construct the predictor coefficients and marks from its root and the certified seed, using [forward.py](forward.py). In the correction equations use these *exact* marks. In forming the implicit root, the verifier encloses the marks uniformly. The hidden opening parameters, quadratic conjugate, ordering and swap flag follow the archived header of each method. Its 15-stage opening is constructed exactly over a quadratic extension of the quintic field. All its required word identities are checked by exact linear algebra. [Opening construction](open.py)
3. Assemble the explicit tableau by the coefficient formulas of Theorem E, implemented by [correct.py](correct.py) using the [existing certified join](../../realization/certify30/cert2.py). All denominators are separated from zero. This defines every \(a_{ij}\) and \(b_i\) by field operations on the isolated roots. The diagonal and strict upper triangle are exactly zero. The roots have nonsingular square Jacobians after slicing, so they are algebraic over the field of the preceding data. This gives real algebraic values without expanding their minimal polynomials.

[I] The predictor systems have 112 equations each, sliced from 277 coordinates for order 33 and 292 for order 34. The correction systems have 271 equations each, sliced from 426 and 427 coordinates, respectively. All eight tests use a componentwise radius \(10^{-190}\) around the refined center. With a fixed dyadic matrix \(Y\), the verifier bounds \(\|I-YF'(X)\|_\infty=L<1\) and \(\|YF(x_0)\|_\infty+10^{-190} L <10^{-190}\). This proves existence, uniqueness on the slice, and the smaller root enclosure written to the certificate. For a control it shifts the first equation by \(10^{-30}\) and checks that its range excludes zero on the same box. Column selection and refinement guide the search. The inclusion uses outward-rounded Arb matrix arithmetic. [Contraction check](common.py) · [Matrix operations](matrix.c)

## The 68- and 76-stage predictors

[P] Write \(K=16,17\), respectively, \((Ju)(t)=\int_0^t u(s)\,ds\), \(E_xu=u(x)\), and \(I_xu=(Ju)(x)\). Start from the 39-stage order-18 seed or the 47-stage order-20 seed, then append its endpoint. The initial moment rows are \(E_0,E_1\) and \(b^TC^j\) of degree \(q-1-j\), representing integration against \(t^j\) on \([0,1]\). These weighted identities follow by grafting leaves at the root in the seed order conditions. [Order-18 seed](../certify-18-19/README.md) · [Order-20 seed](../../realization/checks/orders20_23_exact/CHECK.md) · [Weighted-row construction](../order27/README.md)

[P, I] Add 15 generic rows at five consecutive degrees starting with \(K-5\), with multiplicities 1, 2, 3, 4 and 5. For a new functional \(f\) of degree \(h\) and node \(y\), the equations put both \(fJ\) and \(f((t-y)\cdot)\) in the available degree-\((h-1)\) span. The system uses all independent residuals of the fits on fixed regular minors. Lemma D eliminates dependent multiplication residuals. Its hypotheses hold for the initial integral rows by integration by parts and multiplication by \(t\), and for every later row by its two predecessor identities. The omitted coordinates of \(JU_{h-2}\), with \(U_j\) the common kernel of the available degree-\(j\) functionals, give a regular minor verified on the final box. [Lemma D and its proof](../../realization/certify28/NOTES.md)

[P, I] For the six top rows, in descending order \(m=6,\ldots,1\), use a combination of the available degree-\(K\) rows and
\[
 T_m=\gamma_m I_{x_m}+\sum_{j<m}(u_{mj}I_{x_j}+v_{mj}E_{x_j}),\qquad \gamma_m\ne0.
\]
Impose both predecessor conditions on \(T_m\). For \(m=1\) set \(y=x_1\). The identity \(I_x((t-x)u)=-I_xJu\) then supplies its multiplication condition. After these six rows, append the six evaluations in ascending order. At each step the earlier evaluations and integrals isolate \(I_{x_m}\) from \(T_m\). For a seventh mark impose its single integral residual on the remaining kernel. The last evaluation completes the degree-\(K\) dual by a certified square minor. Integration gives dense order \(K+1\). This costs \(39+1+15+6+7=68\) or \(47+1+15+6+7=76\) stages. [Predictor equations and ranks](predict.py)

[P] For nonlinear order, Lemma A requires \(2v\ge h+1\) on the support of each signed multiplication predecessor, where \(v\) is the stage error valuation. The order-18 seed has valuation at least nine off stages 2–14, where its weights vanish. For the order-20 seed we give the support argument below. New signed rows propagate valuation at least nine, sufficient up to \(h=17\). Evaluation at its own node has zero multiplication predecessor. Lemma B gives the dense formula from the coefficient rows. [Order-18 forest support](../../realization/checks/orders18_19_exact/CHECK.md) · [Lemmas A, B and Theorem E](../../realization/nonlinear/build/NOTES.md)

**Support of the 47-stage seed [P].** Its own Theorem E construction used a dense-order-nine predictor with 22 stages and five marked stages, numbered 1, 14, 20, 21, 22. Write \(Y\) for that predictor polynomial and \(F_\pi\) for the interpolant of the marked values \(k_i-Y'(x_i)\). In the coefficient formula for its output, hold all subsequent stage derivatives fixed and take the coefficient of an unmarked predictor derivative in \(V=Y'+F_\pi\). This coefficient is a polynomial of degree at most eight, zero at all five marks. It therefore has the form \(\pi r\) with \(\deg r\le3\). The seed output weight at this position is its integral minus the correction quadrature applied to it, as follows by substituting \(G_s=z_s(k_s-V(X_s))\) into the output formula. The chain moment identities integrate \(\pi r\) exactly through degree three. Thus this weight is exactly zero. The five marks have state error \(O(h^{10})\). Every one of the 25 correction stages also has state error \(O(h^{10})\): \(F=hf(Y)-Y'=O(h^{10})\), so \(F_\pi=O(h^{10})\), and triangular induction in \(w=y(JF_\pi)+A_2G\) gives \(w_s,G_s=O(h^{10})\). The entire weight support therefore has valuation at least ten. The new predictor code checks that its multiplication predecessors vanish identically on all 17 unmarked seed coordinates. [Seed join and marks](../../realization/checks/orders20_23_exact/second20.py) · [Stage and output formulas](../../realization/nonlinear/build/NOTES.md)

## The correction and exact order

[P, I] Here \(e=14\), with nine physical marks in both cases. The chain has length nine for order 33 and ten for order 34. The 30 new pre-chain stages, exact opening and chain cost 54 or 55 stages. The stage equations, Lemma-D minors and chain moment fits are those of the certified order-30 correction, with the new marks, chain lengths and roots. The chain recurrence and the predecessor fits supply H1 and H2. The code verifies full degree-14 rank, a nonzero terminal coefficient at every stage, and separation of all reflected nodes from the marks (H3). The opening inclusions needed by Lemma D were also verified by exact field reduction on the actual base rows for each archive member. [Opening inclusion checks](logs/opening-spans.log). Theorem E gives classical order at least \((K+1)+14+2\). Interval evaluation of \((p+1)b^T(A\mathbf1)^p-1\), with componentwise powers, gives the nonzero enclosures in the logs. This proves classical order exactly \(p\) in every case. [Correction proof](../../realization/certify30/NOTES.md) · [Order-33 replay](logs/order33.log) · [Order-34 replay](logs/order34.log)

## Reproduction

From the repository root, with Python 3, NumPy, SciPy, SymPy, mpmath, a C compiler and FLINT 3 available through pkg-config, run

```sh
sh cgpt/exact33-34/run.sh
```

A subset can be requested, for example `sh cgpt/exact33-34/run.sh A33t_1 B34a_59`. Each subprocess runs single-threaded under the project's time and memory limiter. The verifier rebuilds both seed enclosures as needed, checks the archived slices and controls, reconstructs the coefficients, and compares each new tableau with its stored export byte for byte. The optional `slice` and `refine` modes of the two equation scripts reconstruct the search for a slice and root center.
