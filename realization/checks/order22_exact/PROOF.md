# Existence proof for order 22 with 56 stages

Written by ChatGPT (2026-12-08). This is the first section of its note `order22-and-IIbeta.md` in `cgpt/priority-work/`, copied without changes except for the links. The programs are in that folder.
Checked in [CHECK.md](CHECK.md), which also closes one gap in the argument of `join21.py` (Section 5) and proves a lemma that is only sketched here (Section 3). Not peer reviewed.

## An explicit method of classical order 22

There exists a strictly explicit 56-stage Runge–Kutta method with real algebraic coefficients and classical order exactly 22. The new certificate matches the numerical stage count in the project's [order-22 construction](../../moderate/explicit20to22/NOTES.md). The exported coefficients realize the same layout, with free choices in the reflected stages. Every exported coefficient has error below $4.76\times10^{-85}\max(1,|a|)$, where $a$ denotes its exact value. The project's lower bound is 44.

[Tableau](../../../search/solutions/s56_p22_cgpt.txt) · [Certificate driver](../../../cgpt/priority-work/full22.py) · [Interval log](../../../cgpt/priority-work/full22.log)

### The predictor

Start with the small-coefficient 19-stage order-12 seed and its endpoint. The driver reruns its [two interval certificates](../../one_more/order12_opt/refine.py) and transfers the full integer endpoints for its tableau. Let $Jp(t)=\int_0^t p(s)\,ds$, $C=\operatorname{diag}(c)$, and let powers of stage vectors be entrywise. On the live seed stages errors through degree four vanish. All degree-five errors are multiples of one profile. Indeed the seed's defect space in degree five is the sum of the exceptional coordinate space and one line. Its rooted-forest propagation proof also contains the forest defects through this degree. A nonzero representative is $t=Ac^4-c^5/5$, as seen at the fifth stage. All signed rows used from the seed vanish on the exceptional coordinates. [Seed proof, Sections 3–6](../../checks/one_more_order12_nonlinear/CHECK.md)

Use branch B of the [30-stage predictor](../../moderate/explicit3/NOTES.md). The six preparation stages have orders 8, 9, 9, 10, 10, 10. Four evaluation stages follow. The first two preparation stages share their node $s$. The multiplication predecessor for the second vanishes at the first because its functional kills $(t-s)q$, where $q$ spans the seed kernel in degree seven and the first preparation functional takes the value one on $q$.

The fourteen predictor equations consist of eleven linear-order compatibility conditions and three nonlinear branching conditions. Here “linear-order” refers to words in $A,C$. These eleven equations depend nonlinearly on the stage parameters. The implementation uses monomials, exact moments on $[0,6/5]$ for the three lower dual functionals, and ordinary elimination. To see the compatibility conditions explicitly, write $d=(t-s)q$. After the three lower stages the degree-nine kernel has basis

$$
Jd,\qquad (t-h)d,\qquad J^2q-\eta d.
$$

At each of the next three stages the functional must kill the integrated and node-shifted kernel. Its own evaluation cuts that kernel by one dimension. This gives six, four and one conditions, since the last node is recovered by division. At the first of the three stages one may impose $T(Jd)=0$ in place of $T(J((t-h)d))=0$ on this branch. Indeed $J((t-h)d)=(t-h)Jd-J^2d$, and the other conditions already give $T((t-y)Jd)=T(J^2d)=0$.

The only additional nonlinear conditions needed on the three order-ten rows $r$ are $r(t^{\odot2})=0$, with the profile extended stage by stage. On a new stage with multiplication coefficients $m$ and normalization $z$, its profile value is $mt/z$. The first potentially missing Taylor term on a signed row is quadratic in the common degree-five error. Lower preparation rows meet the valuation requirement directly. The seed endpoint and the unit rows at the final four marks evaluate their respective integrated predecessors. This is the one-profile extension of the stage lemma in Section 4a of the predictor construction.

For these fourteen equations the interval test gives contraction below $3.88\times10^{-82}$ on a box of radius $10^{-115}$. All divisions realizing the stages use interval pivots bounded away from zero.

**The fourth mark has an explicit formula.** Once the first three internal marks $x_1,x_2,x_3$ are known, set

$$
W(t)=t^2(t-1)^2\prod_{j=1}^3(t-x_j)^2,\qquad
x_4=\frac{\int_0^1 tW(t)\,dt}{\int_0^1 W(t)\,dt}.
$$

For a polynomial $u$ in the remaining degree-ten kernel, both $u$ and $Ju$ vanish at $0,1,x_1,x_2,x_3$. Evaluation gives the former, and the three prepared integral rows and the seed moments give the latter. Hence $Ju=W(At+B)$. The second seed moment gives $0=\int_0^1tu(t)\,dt=-\int_0^1 Ju(t)\,dt$, forcing $B=-Ax_4$. Since $W$ is nonnegative and nonzero on the real interval, its mean $x_4$ lies strictly between zero and one. The evaluated box also separates it from the other marks. The last integral predecessor therefore exists. The final rank check constructs all eleven dense rows.

An independent recurrence evaluates all 3,047 rooted trees through order eleven on all eleven dense rows and five noninitial marked stages. Every residual interval contains zero and has absolute upper bound below $7.3\times10^{-164}$. This is a cross-check on the stage proof. [Predictor equations](../../../cgpt/priority-work/predict22.py) · [All-tree cross-check](../../../cgpt/priority-work/predict22_audit.log)

### The adjoint and the join

Feed the four enclosed predictor marks directly into the seven-equation [opening-5 construction](../orders16_21_exact/PROOF.md). The normalized marks enter the terminal weight polynomial, so their uncertainty propagates into both the residuals and the Jacobian. Fix the first chain node at the scaled value from the numerical solution. The Krawczyk test passes on a box of radius $10^{-90}$, with contraction below $6.83\times10^{-60}$. The repeated-node, rank, support and separation checks are those of the order-21 construction. The exact opening check covers all 1,023 words through length nine.

Apply [Theorem E](../../nonlinear/build/NOTES.md) with dense order 11, reflected degree 9, six existing marks and a six-stage chain. This gives $11+9+2=22$ with $30+(15+5+6)=56$ stages. Both systems have isolated regular zeros over algebraic input data. All subsequent operations preserve real algebraicity. The enclosure for $23b^Tc^{22}-1$ is centered near $-1.50\times10^{-10}$ with radius below $4.6\times10^{-102}$, giving exact order 22. Three power-series tests and a random-forest test also read back the exported tableau. [Series tests](../../../cgpt/priority-work/series22.log) · [Forest test](../../../cgpt/priority-work/forest22.log)

### Reproduction

From the root of the repository, with Python 3, SymPy, mpmath and FLINT installed:

    p=cgpt/priority-work
    cc -shared -fPIC -O2 cgpt/order21/field.c $(pkg-config --cflags --libs flint) -o field.so
    RK21_FIELD=./field.so python3 -B "$p/full22.py"
    python3 -B "$p/predict22_audit.py"
