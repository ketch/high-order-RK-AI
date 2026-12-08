# A 74-stage explicit Runge–Kutta method of order 24

The tableau is defined over the real number field
\[
 K=\mathbb Q(\sqrt3,\alpha),\qquad
 \alpha=\sqrt{(7+2\sqrt7)/21}.
\]
The endpoint construction gives classical order 24 for general nonlinear systems. The order-24 row in Section 6 of [the construction notes](../../realization/nonlinear/build/NOTES.md) gives 76 stages and a lower bound of 49. The earlier [75-stage variant](../lower-bound-slack-constructions.md) was checked over a prime field. The [new higher-order counts](../../realization/moderate/explicit3/NOTES.md) also project 67 stages at order 24. That entry is explicitly marked heuristic and has no tableau.

## Stage count and predictor

Apply Theorem E of the construction notes with dense order \(n=11\), adjoint degree \(e=11\), and \(I=5\). This requires \(g=n+1-I=7\) marks and gives endpoint order \(n+e+2=24\). Take predictor scale \(a=2/3\), adjoint scale \(d=1/5\), and physical marks
\[
 0,\quad 1-dc_i\quad (i=2,\ldots,6),\quad 2/3 ,
\]
where \(c_i\) are the unscaled seed abscissae, numbered from one. Use the [32-stage dense order-eleven predictor](../order23/README.md) with its three nonzero prescribed marks. Adding the remaining three evaluations gives 35 stages. The constructor checks the dense output coefficients and every marked evaluation on all 3,047 rooted trees through order eleven in \(K\).

## Adjoint construction

Start with the same 26-stage dense order-ten block used to build the predictor. For the adjoint only the linear word conditions matter. Append two stages at 6 and 7 realizing the degree-ten functionals \(f\mapsto\int_0^{21}f\) and \(f\mapsto\int_0^{22}f\), respectively. At this point the realized degree-ten functionals have a common kernel of dimension four on \(\mathcal P_{10}\).

Write \(Jf(t)=\int_0^t f(s)\,ds\), let \(\pi\) be the monic node polynomial on the seven physical marks, and set
\[
 \psi_5(f)=d^{-1}\int_0^1\pi(1-s)f(s/d)\,ds,
 \quad x_j=14+j,\quad
 \psi_{j-1}(f)=\psi_j((t-x_j)f)\quad (j=5,\ldots,1).
\]
Put \(F_0=\psi_0\), \(F_j=\psi_j\circ J\) for \(j\ge1\). The goal is five consecutive degree-twelve rows \(r_j\) at \(x_j\) satisfying \(r_j(C-x_j)=r_{j-1}\), starting with a degree-eleven row for \(F_0\).

Prepare six rows of degree eleven. For \(k=5,4,3,2\), in that order, take a new stage at \(x=13-k\) with functional
\[
 G_k\in\mathrm{span}(F_0,\ldots,F_k,\psi_1,\ldots,\psi_{k-1}).
\]
Choose coefficients with nonzero \(F_k\) coefficient so that \(G_k\) annihilates \(JU\) and \((t-x)U\), where \(U\subseteq\mathcal P_{10}\) is the current common kernel. These constraints ensure both predecessors are available. Exact row reduction checks that the required coefficient is nonzero and that the successive kernel dimensions are 4, 3, 2, 1. The fifth and sixth rows, at 12 and 13, realize \(F_1\) and \(F_0+F_1+\sum_{k=2}^5G_k\). Subtraction now gives \(r_0\). In the forward order \(j=1,\dots,5\), the representation of \(G_j\) gives the integration predecessor \(F_j\) as soon as rows for \(\psi_1,\ldots,\psi_{j-1}\) are present (for \(j=1\), use the prepared \(F_1\) directly).

For clarity, a stage realizing \(\nu\) at a new abscissa \(x\) can be formed from rows \(g,h\) realizing \(\nu\circ J\) and \(\nu((t-x)\,\cdot)\) one degree lower. Put \(m_i=-h_i/(c_i-x)\). Append the matrix row \(g+mA\) and input \(\nu(1)+mz\). Then the extended row \(r=(-m,1)\) satisfies
\[
 rA=(g,0),\qquad r(C-x)=(h,0),\qquad rz=\nu(1).
\]
Induction on word length gives the claimed degree. Using \(h=r_{j-1}\) gives the required chain. Consequently \(r_5 C^i\) has degree twelve for \(0\le i\le4\) and degree eleven for \(i=5\), with the moments prescribed by Theorem E after scaling. The rows for evaluation at zero, \(F_0,\ldots,F_5\), and \(\psi_1,\dots,\psi_5\) give a basis of the dual of \(\mathcal P_{11}\), as checked by a twelve-dimensional moment solve.

Finally conjugate the adjoint by \(T=I+e_{13}e_7^T+e_{14}e_8^T\). The paired abscissae coincide, so \(T\) commutes with \(C\). The transformed row \(r_5 T^{-1}\) vanishes precisely at stages 2 through 6. The constructor checks the zero entries structurally, the mark coincidences in \(K\), and the nonzero entries by specialization at a split prime. This gives the support condition (H3). The adjoint uses \(26+2+6+5=39\) stages, giving 74 altogether.

## Coefficients and checks

The compressed JSON gives an exact arithmetic circuit. A node beginning with K contains rational coefficients in ascending powers of \(\theta=\sqrt3+\alpha\). Each other node applies its indicated binary operation to two earlier nodes. The lists A and b reference nodes by zero-based index. Row \(i\) stores the \(i\) entries strictly below the diagonal. The text tableau uses one-based indices and 150 significant digits.

Run from the repository root with FLINT, mpmath, NumPy and Numba available.

```sh
cc -shared -fPIC -O2 cgpt/order21/field.c $(pkg-config --cflags --libs flint) -o /tmp/rk-field.so
PYTHONINTMAXSTRDIGITS=0 RK21_FIELD=/tmp/rk-field.so python3 -B cgpt/order24/construct.py
PYTHONINTMAXSTRDIGITS=0 python3 -B cgpt/order24/check_tableau.py 0
PYTHONINTMAXSTRDIGITS=0 python3 -B cgpt/order24/check_tableau.py 1
PYTHONINTMAXSTRDIGITS=0 python3 -B cgpt/order24/check_tableau.py real
```

The forest checks use only the exported tableau. They propagate the span of all homogeneous forests at each order, including the exact target as an extra coordinate. A nonzero order-25 defect at a good prime also proves a nonzero defect over \(K\).

The exported tableau passed all forest conditions through order 24 at both primes. The residues of \(25! b^T A^{24}\mathbf 1-1\) are 1043572069 modulo 2147483579 and 1486016069 modulo 2147483399. Thus the method has exactly order 24. At 450-digit working precision the largest coefficient difference from the decimal file, scaled by the larger of one and the exact coefficient magnitude, was \(4.71\times10^{-150}\) or less.
