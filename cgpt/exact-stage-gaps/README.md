# Exact stage bounds for nonlinear explicit Runge–Kutta methods

Each linked tableau has a certified realization over the real algebraic numbers. The scripts specify the exact coefficients by algebraic operations and isolated real roots. The text files give decimal approximations. The counts concern classical order on general nonlinear systems.

| Order | Predictor + adjoint | Certified tableau | Best numerical count found in project | Remaining difference |
|---:|---:|---:|---:|---:|
| 18 | 18 + 22 | [40](s40-p18.txt) (removed 2026-12-12; see realization/cleanup/METHODS.md) | 40 | 0 |
| 19 | 22 + 22 | [44](s44-p19.txt) (removed 2026-12-12; see realization/cleanup/METHODS.md) | 44 | 0 |
| 20 | 26 + 23 | [49](s49-p20.txt) (removed 2026-12-12; see realization/cleanup/METHODS.md) | 48 | 1 |
| 24 | 38 + 35 | [73](s73-p24.txt) (removed 2026-12-12; see realization/cleanup/METHODS.md) | 66 | 7 |
| 25 | 41 + 35 | [76](s76-p25.txt) (removed 2026-12-12; see realization/cleanup/METHODS.md) | 72 | 4 |
| 26 | 40 + 41 | [81](s81-p26.txt) (removed 2026-12-12; see realization/cleanup/METHODS.md) | 78 | 3 |
| 28 | 47 + 47 | [94](s94-p28.txt) (removed 2026-12-12; see realization/cleanup/METHODS.md) | 91 | 3 |
| 29 | 53 + 47 | [100](s100-p29.txt) (removed 2026-12-12; see realization/cleanup/METHODS.md) | 97 | 3 |
| 30 | 52 + 54 | [106](s106-p30.txt) (removed 2026-12-12; see realization/cleanup/METHODS.md) | 103 | 3 |

The stage difference compares two upper bounds. The numerical benchmarks come from [orders 18–22](../../realization/moderate/explicit17to21/NOTES.md), [orders 24 and 26](../../realization/moderate/explicit5/NOTES.md), [order 25](../../realization/moderate/explicit6/NOTES.md), and [orders 28–30](../../realization/moderate/explicit4/NOTES.md). For comparison, the [88-stage order-27 certificate](../order27/README.md) already bounded orders 25–26, and the [116-stage order-31 certificate](../order31/README.md) bounded orders 28–30. At order 28 the new construction removes 22 of the 25 stages between that inherited bound and the numerical method. None of these comparisons establishes stage minimality.

## A six-equation certificate for orders 18–20

Use [Theorem E](../../realization/nonlinear/build/NOTES.md) with dense predictor order \(n=8,9,10\) respectively and adjoint degree \(e=8\). It gives classical order \(n+e+2\). The adjoints have the 11-stage opening of [Section 2 of the seed proof](../../realization/checks/order14_nonlinear/CHECK.md), two degree-seven stages, four degree-eight stages, and a chain of length five, five, or six. The following argument certifies the branch described in [the numerical construction, Section 4](../../realization/moderate/explicit17to21/NOTES.md).

For physical marks with monic node polynomial \(\pi\), adjoint scale \(d\), and chain nodes \(x_i\), put
\[
 f_I(h)=d^{-1}\int_0^1\pi(1-s)h(s/d)\,ds,\quad
 f_{i-1}(h)=f_i((t-x_i)h),\quad g_i=f_i J,\qquad Jh(t)=\int_0^t h(s)\,ds .
\]
All moments are computed by integrating monomials exactly. With opening parameter \(D\), put
\[
 v=t-12(D+1)(t^3/6-t^4/6+t^5/20),\quad o=Jv,\quad u=Jo,
 \quad b_1=Ju,\quad b_2=(t-X)u .
\]
Choose \(X\) by \(f_0(b_2)=0\). Set \(F_0=f_0,F_1=g_1\) and choose \(F_2=g_2+z_{21}f_1\) to kill \(b_2\). Choose \(b_3=t^2o-c_1to-c_2o-c_3u\) to annihilate \(F_0,F_1,F_2\). For \(i=3,4\) set \(F_i=g_i+\sum_{j=1}^{i-1}z_{ij}f_j\). Choose the coefficients of \(F_3\) by its values zero on \(b_1,b_3\), and those of \(F_4\) by its values zero on \(b_1,b_2,b_3\). Finally choose the monic quintic \(b_4=t^5-\sum_{j=1}^4 h_jt^j\) to annihilate \(F_0,\ldots,F_3\).

The six remaining scalar equations are
\[
 f_0(b_1)=g_1(b_1)=f_1(b_1)=g_2(b_1)=F_3(b_2)=F_4(b_4)=0.
\]
They imply that every \(F_i\) annihilates every \(b_j\). In particular \(g_1(b_2)=f_0(b_1)+(x_1-X)f_1(b_1)-g_1(b_1)\), by integration by parts. This choice of \(b_4\) replaces the numerical determinant and its orthogonalization with a regular four-by-four solve and a single scalar residual.

[chain_root.py](chain_root.py) varies \((d,a,x_2,x_3,x_4,x_5)\), fixing \(D,x_1\) and any sixth node. Here \(a\) scales the predictor's normalized marks. Interval Gaussian elimination certifies all pivot denominators. Interval automatic differentiation gives a strict Krawczyk inclusion for the six equations. The starting box has radius \(10^{-90}\) in each coordinate. In the order-19 calculation the normalized marks are enclosed algebraic parameters from a separate inclusion, and their full enclosures enter the second inclusion. Clearing nonvanishing denominators gives isolated roots of polynomial equations over a real algebraic field.

### Realizing the adjoint

After the opening the common kernel at degree six is spanned by \(v,o,tv\). Choose two distinct rational nodes \(w_1,w_2\). The two degree-seven functionals vanish on \(o,u,to\) and take values \((1,w_i,w_i^2)\) on \((v,tv,t^2v)\). They therefore satisfy both predecessor conditions on the degree-six kernel. The opening's degree-seven functional annihilates all six listed polynomials by substitution. Rank then gives the new common kernel at degree seven as \(\langle o,to,u,y\rangle\), where \(y=(t-w_1)(t-w_2)v\).

Write \(B=\langle b_1,b_2,b_3,b_4\rangle\). The eight polynomials \((b_1,b_2,b_3,b_4,o,to,u,y)\) form a basis of \(t\mathcal P_7\), as verified by interval elimination. All four new degree-eight functionals kill \(B\) and the constant. The first takes values \((0,0,0,1)\) on the last four basis vectors. Its node is its value on \(ty\). Integration by parts puts \(Jy\) in the span of \(o,to,t^2o,u,tu,b_1\), which this functional kills. The other integration and multiplication conditions follow from the definitions of \(b_1,b_2,b_3\). After this stage the common degree-seven kernel is \(\langle o,to,u\rangle\).

At each of the two distinct real roots \(r\) of \(r^2-c_1r-c_2=0\), append the functional taking values \((1,r,0,1)\) on \((o,to,u,y)\). The quadratic enforces the multiplication predecessor on \(to\). Both integration predecessors vanish on the current kernel because \(J(to)=tu-b_1\). These two stages leave only \(u\) in the degree-seven kernel. The fourth functional takes values \((0,0,1,1)\) at node \(X\), with predecessors on \(u\) given by \(b_1,b_2\). Together with evaluation at zero the four rows span the annihilator of \(B\) on \(\mathcal P_8\).

Thus a row for \(f_0\) exists. For chain stage \(i\le4\), its integration predecessor \(g_i\) is the sum of a functional annihilating \(B\) and a combination of earlier \(f_j\). Its multiplication predecessor is exactly the preceding row since \(f_i((t-x_i)h)=f_{i-1}(h)\). The matrix \((f_i(b_j))_{1\le i,j\le4}\) is certified nonsingular, so all subsequent integration predecessors exist as well. The resulting row chain gives H1 and H2 of Theorem E. Every component of the terminal row and every difference between a reflected stage abscissa and a physical mark excludes zero, verifying H3. All row ranks used for representation attain the smaller matrix dimension and are witnessed by nonzero interval minors.

### Three nonlinear predictors

* **Order 18.** Use the Cooper–Verner 18-stage dense order-eight construction from [the certified predictor](../../realization/moderate/cert15/NOTES.md). The two normalized interior marks can be chosen rationally. All its nonzero denominators and normalization factors are rechecked at the chosen marks. The nonlinear seed and its live-stage valuations are those of that certificate.
* **Order 19.** Use the 15-stage Stepanov seed and its endpoint. At degree six the seed has a one-dimensional kernel generated by \(q\). In the notation of [the predictor construction, Sections 4 and 8](../../realization/moderate/explicit/NOTES.md), let \(T=I_y-h_1 I_x-h_2E_x\), \(I_x h=Jh(x)\), and \(g=(t-s)q\). Impose that \(T\) annihilates \(J^2q,(t-s)Jq,(t-s)g,g\), and that \(J^2g(x)=0\). The condition \(T(g)=0\) permits the repeated node \(s\) without dividing by zero. After the marks \(x,y\), the remaining degree-eight kernel is generated by a monic polynomial \(k\) computed by a regular linear solve. Impose \(Jk(z)=0\) for the third mark. [order19.py](order19.py) isolates all six unknowns simultaneously and constructs the six additional stages. Weighted seed rows use only stages with error valuation at least five, sufficient for signed degree eight. [seed19.py](seed19.py) checks this and all 1,205 seed order conditions exactly in the degree-eight number field. The final three evaluations have zero multiplication predecessor. The certified degree-eight rank gives dense order nine.
* **Order 20.** Use Zhang's 26-stage dense order-ten predictor, with three rational normalized marks close to the order-19 marks. [dense10.py](dense10.py) uses the existing exact number-field implementation to verify all 1,205 trees for the predictor's dense coefficients and marks before exporting them. To extend the adjoint, append a sixth terminal node \(R\). On the first five levels this multiplies the old moment weight by \(t-R\). Up to a common scalar this factor is \(1-t/R\), so the old regular root supplies a starting point at \(1/R=0\). [order20.py](order20.py) uses \(R=-10^6\), refines by Newton iteration, and verifies a fresh interval inclusion and the terminal support at this finite value. This yields 49 stages.

The [same six-equation test at order 21](adjoint21.log) also passes when the normalized marks are fixed to their recorded decimal ratios. A 53-stage certificate would require a compatible 30-stage dense order-eleven predictor, including its quadratic nonlinear conditions. The adjoint inclusion alone leaves that compatibility open.

## Rational moment constructions at orders 24–30

[certify.py](certify.py) instantiates the [order-27 construction and proof](../order27/README.md) at six additional orders. For each row below \(K=n-1\) is the highest signed predictor degree, \(e\) the adjoint degree and \(I\) the chain length. The seed orders refer to the nonlinear predictor and reflected linear adjoint, respectively.

| Order | Seed orders | \(K\) | \(e\) | \(I\) | Physical marks |
|---:|---:|---:|---:|---:|---:|
| 24 | 14, 12 | 10 | 11 | 3 | 9 |
| 25 | 14, 12 | 11 | 11 | 3 | 10 |
| 26 | 14, 12 | 11 | 12 | 4 | 9 |
| 28 | 15, 14 | 12 | 13 | 4 | 10 |
| 29 | 15, 14 | 13 | 13 | 4 | 11 |
| 30 | 15, 14 | 13 | 14 | 5 | 10 |

The nonlinear seeds have stage error valuation at least six (order 14) or seven (order 15) on the support of every weighted seed row. This follows from the zero-weight exceptional stages in Sections 5–6 of the [order-14](../../realization/checks/order14_nonlinear/CHECK.md) and [order-15](../../realization/checks/order15_28/CHECK.md) certificates. Consequently \(2v\ge K+1\) for the signed rows in the table. Lemma A preserves this valuation at each signed stage. Mark evaluations use zero multiplication predecessor.

In both blocks the generic rows satisfy the integration and multiplication predecessor equations by construction. A predictor preparation row in the span of the first \(k\) integrals and first \(k-1\) evaluations has a nonzero coefficient on integral \(k\). Preparing these rows in descending order allows evaluation stages in ascending order. On the adjoint side use the same operation with \(F_0=f_0,F_i=f_iJ\), preparing combinations with nonzero coefficient on \(F_k\) before constructing the chain in ascending order. The exact degrees and nodes are specified in the script. At orders 29 and 30 [prepared.py](prepared.py) fixes the leading coefficient to one and inverts a certified full-row-rank minor of the predecessor system. This avoids large rational intermediate coefficients. It updates the common kernel by its exact codimension-one intersection, with a certified nonzero pivot. The rank, support, normalization and mark separation checks then give the hypotheses of Theorem E for \(p=K+e+3\).

## Verification

For every method the interval for \((p+1)b^Tc^p-1\) excludes zero, proving exact order \(p\). The per-order logs give the certified error of the decimal export, scaled entrywise by the larger of one and the absolute exact coefficient. Independent series tests read the exported files and compare three nonlinear systems through the next order. The forest tests at orders 18–20 give a second numerical cross-check.

Run the following from the repository root with Python 3 and mpmath. The order-20 predictor and independent order-19 seed audit also use FLINT.

```sh
dir=cgpt/exact-stage-gaps
python3 -B "$dir/order18.py"
python3 -B "$dir/order19.py"
cc -shared -fPIC -O2 cgpt/order21/field.c $(pkg-config --cflags --libs flint) -o /tmp/rk21-field.so
RK21_FIELD=/tmp/rk21-field.so python3 -B "$dir/seed19.py"
RK21_FIELD=/tmp/rk21-field.so python3 -B "$dir/order20.py"
for p in 24 25 26 28 29 30; do python3 -B "$dir/certify.py" "$p"; done
python3 -B realization/moderate/explicit2/series_test.py "$dir/s44-p19.txt" 44 19
python3 -B realization/checks/tools/forest_random.py "$dir/s44-p19.txt" 44 19 7 145
```
