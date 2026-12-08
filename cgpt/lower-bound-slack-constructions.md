# Choosing the extra stage from the residual polynomial space

## An endpoint construction at the dimension threshold

In the order-12 lower bound, an evaluation row supported early and a polynomial column supported late force a partial integral to vanish. At equality the Lobatto conditions have already fixed the nodes. For a construction, keep the residual polynomial space but leave the node of a new endpoint stage free until after imposing the vanishing moment. The following uses the endpoint theorem E in the nonlinear construction; it does not assume that the lower-bound opening classifies all methods with one more stage.

Write $U\subset\mathcal P_e$ for the unresolved polynomials in the reflected linear system, $\psi$ for the endpoint functional, and $J$ for integration from zero. In the first case $\dim U=2$, suppose $u$ spans the kernel of $v\mapsto\psi(Jv)$ on $U$ and $\psi(u)\ne0$. Set
$$x=\psi(tu)/\psi(u).$$
Then both $\psi(Ju)$ and $\psi((t-x)u)$ vanish. If the front is at $e-1$, use a stage of order $e$ to cut $U$ down to the line through $u$. The next stage can realize $\psi$ at order $e+1$ with node $x$, because the two required functionals are available at order $e$. It removes the last direction because $\psi(u)\ne0$. Its row $r$ has $rC$ of order $e$ with functional $\psi(t\,\cdot)$, by the adding-a-stage formula. Thus Theorem E applies with $I=1$, saving one evaluation compared with $I=0$, subject to its usual support condition H3 and admissible node choices. For a prescribed node the two equations on $U$ would generally have independent left sides. Choosing $x$ solves exactly the missing scalar equation over the base field.

More generally, take $\dim U=2I$ and form
$$W=\{u\in U:\psi(t^jJu)=0,\quad 0\le j<I\}.$$
Assume $\dim W=I$ and that the pairing $(u,a)\mapsto\psi(au)$ between $W$ and $\mathcal P_{I-1}$ is nonsingular. There is then a unique monic $Q$ of degree $I$ such that $\psi(Qu)=0$ on $W$. Factor $Q=\prod_{i=1}^I(t-x_i)$. If it splits with distinct usable nodes, cut down to $W$ and take the successive functionals $\psi p_i$ where $p_i=\prod_{v>i}(t-x_v)$ for $i=1,\ldots,I$. Their integration predecessors vanish on $W$ by its definition. The first multiplication predecessor vanishes there by the choice of $Q$; subsequent ones come from the preceding stage. Since the $p_i$ span $\mathcal P_{I-1}$, these stages remove all of $W$. Repeated use of $r_i(C-x_i)=r_{i-1}$ gives H1 and H2 in Theorem E. The sign convention here absorbs the minus sign into the predecessor row. H3 must still be checked. The same argument works with a chosen $I$-dimensional subspace in a larger kernel. If the preceding front is incomplete, the implementation tests the actual predecessor equations at every stage.

This replaces the sufficient dimension $2I+1$ for prescribed nodes in Lemma D by $2I$ under explicit moment and root conditions. For $I>1$, nonsingularity alone does not ensure real roots.

### Computations

| Classical order | Project endpoint stages | Adapted stages | Field checked |
|---:|---:|---:|---|
| 8 | 12 | 11 | rational |
| 10 | 17 | 16 | rational |
| 11 | 20 | 19 | rational |
| 20 | 55 | 54 | prime field |
| 21 | 61 | 60 | prime field |
| 24 | 76 | 75 | prime field |
| 25 | 82 | 81 | prime field |
| 28 | 99 | 98 | prime field |
| 29 | 106 | 105 | prime field |
| 30 | 111 | 110 | prime field |
| 31 | 119 | 118 | prime field |

The three rational tableaux are in this directory. The project's independent rational checker enumerates all trees through the stated order, and detects a failure at the next order for each. Eleven stages at order eight attains the project lower bound. The order-ten and order-eleven counts improve this construction; known methods use 15 and 17 stages. At order twenty the project reports Zhang's smaller count of 51. The higher-order examples use the prime 2147483579. In particular splitting of the cubic in that field does not certify splitting over the reals.

The generator is `endpoint_slack.py`. The additional checker `check_forest_order.py` uses the span of pairs (stage vector, exact monomial coefficient) for forests of each total degree. Grafting at degree $d$ applies $A$ to the vector and divides the coefficient by $d+1$. Disjoint union multiplies both coordinates componentwise. These operations generate all forests; by bilinearity it suffices to take products of basis elements of the appropriate degrees. Applying the endpoint row to each basis and comparing with the integrated coefficient therefore tests every rooted tree. The generator also has an explicit small-tree test and two nonlinear series tests.

## A uniform saving from surplus rows in the dense construction

Let $T(r)=r(r+1)/2$, $r_f=\min\{r:T(r)\ge f\}$, and $\Delta(q,K)=\sum_{i=q+1}^K r_i+T(r_K-1)$. In a nonlinear generation from dense order $q$ to $K+1$, the construction in realization/nonlinear/PROOF.md uses an extra stage each time the front advances. For this generation only a nonzero order-$f$ null row on the accurate pool is needed. Full support at the final front is unnecessary for extracting a dense output.

At the initial front $q$ the $q+2$ evaluation rows already give a null row. When the front first reaches $f>q$, the layers $f$ through $f+r_f-1$ contain $1+2+\cdots+r_f=T(r_f)$ stage rows of order at least $f$. Each has its own last nonzero coordinate, and the initial evaluation at zero is independent of them. The cap $K$ preserves order at least $f$. Their functionals lie in the $(f+1)$-dimensional dual of $\mathcal P_f$. Hence a nonzero null row is automatic if $T(r_f)>f$. This is the dimension surplus also used for the untruncated linear pipeline in the independent check in realization/checks/quadratic_construct/CHECK.md.

At a triangular $q<f<K$, add just one evaluation stage at a fresh node $x$. An order-$(f-1)$ integration row on $[0,x]$ constructs it with stage error $O(h^{f+1})$, so its evaluation row is good at order $f$. Its functional already has a representative at the front. Their difference is the required null row. All its supporting stages meet the pool accuracy threshold. A nonzero null row $\epsilon$ suffices for the next layer because $\sum_i\epsilon_i/(c_i-x)$ is nonzero as a rational function for distinct pool nodes. The generic node and row choices in step 3 of the nonlinear proof then keep every normalization nonzero. No further layer starts at front $K$, so no auxiliary stage is needed there.

Thus one can take $D(1)=1,D(2)=2$ as upper counts and, for $n\ge3$, $q=\lfloor(n-1)/2\rfloor$, $K=n-1$,
$$D(n)\le D(q)+q+1+\Delta(q,K)+\#\{r:q<T(r)<K\}.$$
These are rational constructions: at each step the forbidden conditions for the generic choices exclude a proper algebraic subset over an infinite field. This argument retains the extra evaluation in the initial pool, independently of how it might be optimized at small orders.

Write $H(m)=\sum_{i=1}^m r_i$ and $a=2\sqrt2/3$. Then $H(m)=am^{3/2}+O(\sqrt m)$: at $m=T(R)$ sum the squares from 1 to $R$, and between consecutive triangular numbers the slope of $am^{3/2}$ differs from $r_i$ by $O(1)$ throughout an interval of length $O(\sqrt m)$. The tail $T(r_K-1)=K+O(\sqrt K)$ and there are $O(\sqrt K)$ triangular fronts. Subtracting $H(n)$ from the recurrence gives an overhead of at most $q+n+O(\sqrt n)$ per generation. Summing over the halving sequence gives
$$D(n)\le a n^{3/2}+3n+O(\sqrt n).$$

At the endpoint take $n=\lfloor(p-1)/2\rfloor$, $e=p-n-2$. Use $D(n)+n$ stages for the predictor and its extra evaluations, then an ordinary, full-support linear system at $e$. The no-auxiliary linear pipeline result in realization/checks/quadratic_construct/CHECK.md gives $1+H(e)+T(r_e-1)=a e^{3/2}+e+O(\sqrt e)$ stages with the support needed in the endpoint proof. Substitution gives
$$S(p)\le \tfrac23 p^{3/2}+\tfrac52 p+O(\sqrt p).$$
Using instead the independently checked construction in realization/quadratic/construct/ORDINARY.md costs at most $e$ more and gives $3p$ in place of $5p/2$. Thus the improvement in the all-orders estimate does not depend entirely on the stronger linear-pipeline argument. Neither estimate improves the leading constant.

For finite orders the displayed recurrence and endpoint count may be used directly. For example they give 847 stages at order 100 and 23,387 at order 1,000 with the no-auxiliary linear endpoint. The optimized order-100 construction in the project has fewer stages modulo a prime (769). The recurrence supplies a characteristic-zero bound.
