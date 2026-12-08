# Positive quadrature and two tests for short tableaux

## A finer bound for nonnegative explicit methods

Let $s_+(p)$ denote the least number of stages when all coefficients of $A$ and $b$ must be nonnegative. In the geometric construction in `realization/nonneg/construct/NOTES.md`, replace the angular covering lemma by the following.

**Lemma.** For degree $n$, put $m=n+1$. Map each available node $t$ on $[0,x]$ to $\theta$ by $t=x\sin^2(\theta/2)$. Adjoin both angular endpoints when measuring mesh gaps. If the largest gap is at most $2/m$, nonnegative weights on the original nodes integrate every polynomial of degree at most $n$ exactly.

**Proof.** By finite-dimensional cone duality take a polynomial $P$ nonnegative on the nodes. Put $U(\theta)=P(x\sin^2(\theta/2))\sin\theta$. It vanishes at both angular endpoints regardless of the sign of $P$ there. Its piecewise linear interpolant on the augmented mesh is nonnegative. On an interval of length $d$, the Green function for linear interpolation gives
$$\int |U-IU|\le (d^2/8)\int |U''|.$$
Indeed, the integral of the absolute kernel at position $s$ in the interval is $s(d-s)/2$. Thus $\int U_-\le (d_{\max}^2/8)\int|U''|$. The trigonometric polynomial $U$ has degree at most $m$. Applying the periodic $L^1$ Bernstein inequality twice gives $\int|U''|\le m^2\int|U|$ on $[0,\pi]$ by oddness. Hence $2\int U_-\le\int|U|$, which gives $\int U\ge0$. This is the required sign of $\int_0^x P$. No function evaluation at $x$ enters this proof.

In the project's geometric groups now take $\rho_m=\cos^2(1/m)$ and $\sigma_m=\sin^2(1/m)$. The gap from zero is at most $2/m$ when the smallest positive relative node is at most $\sigma_m$. The largest gap between successive positive nodes, including the gap to the missing right endpoint, is at most $2\arccos\sqrt{\rho_m}=2/m$. The same stage-order induction therefore gives
$$
s_+(p)\le 1+\sum_{m=2}^p\left\lceil\frac{\log\sin(1/m)}{\log\cos(1/m)}\right\rceil
=\tfrac23 p^3\log p-\tfrac29 p^3+O(p^2\log p).
$$
Each summand is $2m^2\log m+O(\log m+1)$ by Taylor expansion. This improves the old leading constant $32/3$ by a factor of sixteen. The construction concerns real, nonnegative Butcher coefficients.

### The geometric-grid threshold in degree three

A useful benchmark for a sharper lemma is the coarsest infinite grid $\{0,r,r^2,\ldots\}$ carrying a positive cubic-exact rule on $[0,1]$. Its minimum feasible $r$ is $r_*=0.7897693455\ldots$, the root near $0.79$ of
$$H(r)=12r^{14}-6r^{13}-6r^8-2r^7+4r^6+4r-3.$$
In particular the largest Gauss node $g=(1+1/\sqrt3)/2$ is a strict lower bound. For $r<g$, integrate $(r-t)(t-g_-)^2$ by two-point Gauss, with $g_-=1-g$. It has negative integral but is nonnegative on the grid. For $g\le r<r_*$ use $(r-t)(t-r^6)(t-r^7)$, again nonnegative on the grid since $r^6,r^7$ are consecutive. Its integral is $H(r)/12<0$. At $r_*$ the three-node interpolatory rule on $r,r^6,r^7$ integrates cubics since this cubic has zero integral. Its weights are about $0.4971,0.2156,0.2872$ and are strictly positive. Exact checks, including the signs and root isolation, are in the accompanying script. This rules out exact equality with the Gauss endpoint at finite degree; the proposed asymptotic constant based on that endpoint is still possible. A systematic next step is to test products of adjacent-node factors on the finite grids actually used by the construction.

## Filter each half of the order-14 search before joining

In the 12+12 pattern of `realization/one_more/pattern/join14np.py`, each reflected half has $U_6$ a plane in $V_6=t\mathcal P_5$ and $U_7$ a five-dimensional subspace of $V_7=t\mathcal P_6$. Let $B(f,g)=\int_0^1 f(1-t)g(t)\,dt$. The pairing $V_7\times V_6$ has rank six, since after removing the endpoint factors it is the nondegenerate pairing of degrees at most six and five with weight $t(1-t)$. Its left kernel is the line spanned by
$$K(t)=t(429t^6-1287t^5+1485t^4-825t^3+225t^2-27t+1).$$
The factor in parentheses is a shifted Jacobi polynomial. Now $U_7$ must annihilate the opposite plane $U_6$. Its rank on $V_6$ is therefore at most four. Its dimension is five, so **each half must contain $K$ in $U_7$**. Conversely, once this holds, the opposite plane is uniquely prescribed:
$$U_6^{\rm opp}=\{g\in V_6:B(U_7,g)=0\}.$$
The proof applies at the stated dimensions and to the reflected coordinates used for these halves.

Impose membership via the two order-seven functionals $\nu_1(K)=\nu_2(K)=0$ and impose the old-node compatibility equation. Then match the predicted plane in both directions, using orthonormal coordinates for the weighted polynomial pairing. The current nonsymmetric residual in `join14np.py` includes only $B(U_7^R,U_6^L)$ and the two node equations. Theorem J also asks for $B(U_7^L,U_6^R)=0$. Check the latter independently unless a redundancy is proved. The omission cannot invalidate a failed search or either of the separate certificates at 22 and 25 stages.

A numerical half satisfying all three one-sided tests, in the parameter order of that script with old-node option 1, is
$$ (0.7624655115953866,0.9810482563662496,1.0119600791439096,0.5532791217174576,0.789782948803941,0.7586452500611944). $$
The largest residual was $1.1\times10^{-9}$ in double precision. The three singular values of the finite-difference Jacobian were approximately $419,39.5,1.24$. This gives a starting half for continuation; a second half satisfying both matching conditions is still needed.

## A sign obstruction for full classical order near the minimum

For $2k+2\le p$ let $F_k$ be the Cat column defect space. For a real number $a$ set $d_i=b_i(c_i-a)$ and let $r$ be the rank of $F_k$ restricted to the coordinates with $d_i\ne0$. Let $g_1,\ldots,g_{k+1}$ be the shifted Gauss-Legendre nodes. Full nonlinear order implies
$$
\#\{i:d_i>0\}\ge r+\#\{j:g_j>a\},\qquad
\#\{i:d_i<0\}\ge r+\#\{j:g_j<a\}.
$$
Indeed the weighted diagonal form on the stages pairs a product of two degree-$k$ columns against $t-a$ exactly, by grafting at the root. The defect subspace is totally isotropic and orthogonal to the stage polynomial columns. The latter induce $\int (t-a)fg$ on polynomials of degree at most $k$. Its positive and negative indices are exactly the two Gauss-node counts by positive Gaussian quadrature and invertibility of evaluation. Remove the zero coordinates of the stage form, then split off a nondegenerate polynomial subspace realizing these indices. An isotropic subspace of dimension $r$ in its orthogonal complement needs at least $r$ more signs of each kind. The analogous unweighted test needs only $2k+1\le p$ and gives at least $k+1+r$ positive weights and $r$ negative weights.

For the stored order-12 Cat tableau the unweighted test at $k=5$ already fails: there are nine positive weights, nine negative weights and one zero, while numerically the defect rank on the 18 active coordinates is four, requiring ten positive weights. The stored tableau was already known to fail full order. The advantage of this obstruction is that it excludes whole regions with the same signs and a nonvanishing rank minor. For the 19-stage nonlinear problem, partition the family at sign changes and collisions with the six Gauss nodes, and test rank lower bounds by minors before imposing individual branching equations. A pointwise numerical test does not exclude other real branches.
