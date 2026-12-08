# The asymptotic stage exponent for full classical order

Let $S(p)$ be the minimum number of stages of an ordinary explicit RK tableau of classical order $p$, with unrestricted coefficients in a characteristic-zero field. The project's lower bound from rooted caterpillars and its construction of admissible column systems imply
$$
 S(p)=\Theta(p^{3/2}).
$$
The additional step is a nonlinear order lift using a dense predictor. This note counts right-hand-side evaluations. It gives no bounds on coefficient sizes or internal amplification.

## Dense linear sweeps

Write $Jg(x)=\int_0^x g(t)\,dt$. Take an ordinary stage matrix $A$ admissible at $p-1$ in the sense of the pipeline theorem, with $c=A\mathbf1$ and $C=\operatorname{diag}(c)$. There are polynomial output weights $b(x)$ of degree at most $p$, zero at zero, satisfying
$$
 b(x)w(A,C)\mathbf1=(J w(J,t)1)(x),\qquad |w|\le p-1.
$$
Indeed on the word-column span, admissibility makes the right side well-defined as a linear functional. Extend each of its coefficient functionals separately to the stage space. In particular $b(x)\mathbf1=x$. The pipeline and ordinary-tableau construction give a stage count $L(p)\le a p^{3/2}+O(p)$, where $a=2\sqrt{2}/3$.

Here is the precise linear exactness that we need. In the normalized coordinate $x$, consider a formal affine equation
$$
 z'=g(x,h)+M(x,h)z,\qquad z(0)=0.
$$
Suppose that each coefficient of $h^m$ in $g,M$ is a polynomial in $x$ of degree at most $m-1$, with both series starting at $m=1$. Apply the tableau with normalized step one. Its dense output agrees with $z$ modulo $h^{p+1}$. To see this, expand by successive substitution. A chain of $l$ matrix factors and one forcing factor, with time monomials of degrees $d_0,\ldots,d_l$, gives the discrete scalar factor
$$
 b(x) C^{d_0} A C^{d_1}\cdots A C^{d_l}\mathbf1 .
$$
It first occurs at power $h^{l+1+\sum d_i}$. Its exact factor is the matching iterated integral. Through degree $p$ the word length $l+\sum d_i$ is at most $p-1$. This proves the assertion, also for noncommuting matrix coefficients. The same proof at $x=1$ only requires an endpoint Cat tableau of order $p$.

## The nonlinear order lift

Suppose a previous explicit method gives a polynomial dense predictor $P(x)=y_0+h B(x)F_{\rm old}$ of degree at most $q$, with $P(0)=y_0$, agreeing with the exact solution $y(x)$ of $y'=h f(y)$ modulo $h^{q+1}$ as a polynomial identity in $x$. For $q=0$ take $P=y_0$ with no stages. Set
$$
 G(x,z)=h f(P(x)+z)-P'(x),\qquad
 g(x)=G(x,0),\qquad M(x)=h f'(P(x)).
$$
The exact correction $z=y-P$ solves $z'=G(x,z)$ and is $O(h^{q+1})$. Here and below big O denotes formal divisibility in $h$. Differentiating the predictor identity in $x$ shows $g=O(h^{q+1})$. Every coefficient $[h^n]P$ has degree at most $n$ in $x$: through $q$ it is the exact coefficient (a multiple of $x^n$), and thereafter the whole predictor has degree at most $q$. Consequently $g$ and $M$ satisfy the degree assumptions of the affine exactness lemma, including the derivative term $-P'$.

Apply one dense linear sweep to the **nonlinear** correction:
$$
 Z_i=\sum_{j<i}a_{ij}G(c_j,Z_j),\qquad
 P_{\rm new}(x)=P(x)+\sum_i b_i(x)G(c_i,Z_i).
$$
Every $Z_i=O(h^{q+1})$, by induction in explicit stage order. At both the exact correction and all the numerical corrections,
$$
 G(x,z)-g(x)-M(x)z=O(h^{2q+3}).
$$
Replacing $G$ by its affine part therefore changes both the exact and the numerical corrections by $O(h^{2q+3})$. For the exact solution this follows by integrating the difference equation with forcing of that order and $M=O(h)$. For the discrete solution it follows by the same induction over stages, then by the output formula. Affine exactness through $p$ gives
$$
 P_{\rm new}(x)-y(x)=O(h^{p+1})\qquad(q<p\le 2q+2).
$$
The new predictor is polynomial of degree at most $p$ and has initial value $y_0$. The affine equation is used only in the proof.

## Ordinary RK coefficients and full tree order

Set $Y_i=P(c_i)+Z_i$. The new calls are just $f(Y_i)$. Writing $B(c)$ and $B'(c)$ for the matrices of evaluations of the old weight row and its derivative, the combined coefficients are
$$
 A_{\rm new}=\begin{pmatrix} A_{\rm old}&0\\ B(c)-A B'(c)&A\end{pmatrix},
 \qquad
 B_{\rm new}(x)=\big(B(x)-b(x)B'(c),\ b(x)\big).
$$
All coefficients are independent of $h$ and $f$. When $q\ge1$, $B(x)\mathbf1=x$ and $B'(x)\mathbf1=1$, so the cross block has zero row sums. For the constant predictor the cross block is empty. Thus each new stage retains its node $c_i$. The lift applies to autonomous vector fields of arbitrary dimension, and adjoining the clock handles time dependence.

One can directly extract each full rooted-tree condition over the base field. Give every vertex $v$ of a test tree a separate scalar variable with zero initial value and derivative $\prod_{u\text{ child of }v}y_u$ (empty product one). Inducting from the leaves, the exact root value is $(hx)^{|T|}/\gamma(T)$, where $\gamma(T)=|T|\prod_u\gamma(T_u)$. The RK root output is $h^{|T|}$ times the usual elementary weight of $T$. Applying the lift to this polynomial system proves each condition, with repeated branches included. Formal polynomial test fields suffice throughout.

## Stage count

For $p\ge2$ take $q=\lfloor p/2\rfloor$, and use Euler dense output for $p=1$. If $D(p)$ is the stage count of the constructed dense method, then
$$
 D(p)\le D(\lfloor p/2\rfloor)+L(p)
 \le \frac{a}{1-2^{-3/2}}p^{3/2}+O(p).
$$
At the final level the joined endpoint Cat method suffices. Its count is at most $(2/3)p^{3/2}+O(p)$. Using a dense predictor of order $\lfloor p/2\rfloor$ gives the sharper endpoint estimate
$$
 S(p)\le \left(\frac23+\frac{2\sqrt2/3}{2^{3/2}-1}\right)p^{3/2}+O(p)
 \simeq 1.18231\,p^{3/2}+O(p).
$$
The project's Cat lower bound $S(p)\ge p^{3/2}/(3\sqrt2)-O(p)$ supplies the other direction. The exponent needs only the one-sided pipeline upper bound. Joining improves the leading upper constant.

## Finite check

Run `python3 cgpt/check_nonlinear_lift.py` from the repository. It uses the project's prime-field pipeline and rooted-tree generator. Starting with a constant predictor, it forms the full block tableaux at orders 2, 4 and 10 and compares every coefficient of each dense tree weight with $x^{|T|}/\gamma(T)$. The 42-stage order-10 tableau passes all 1,205 trees through order 10. The final sweep on its own fails a branching condition at order five. This checks the implementation in a finite example. The characteristic-zero result above follows from the construction.

Project inputs: `realization/superlinear/PROOF.md`, `realization/quadratic/construct/NOTES.md`, and `realization/quadratic/construct/ORDINARY.md`.
