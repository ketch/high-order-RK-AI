# Endpoint A and the order-nine stage bound

**A holds. Every point of \(\mathrm{Sp}_1(8,11)\) has \(c_{11}=1\).** Together with B and the project’s final reduction, this excludes \(\mathrm{Sp}_0(9,12)\). In particular, an explicit Runge–Kutta method of order nine requires **at least 13 stages**.

The argument below works with symbolic \(n\) until the last step, where I set \(n=1\) and checked twelve two-variable polynomial systems over \(\mathbb Q\). This proves A as needed for order nine. The assertion \(F(n,8,11)\) for every positive integer \(n\) remains open. This proof is new and merits an independent check.

## 1. A right combination vanishing through stage 6 has zero exact polynomial

Use \(L(f)=\int_0^1(1-t)^nf(t)\,dt\), \(Jf(t)=\int_0^t f(s)\,ds\), and absorb \(1/n!\) into \(b\). Assume \(c_{11}\ne1\). The exclusion of \(\mathrm{Sp}_n(8,10)\) gives irreducibility and \(b_{11}\ne0\). Hence
\[
\delta^T=b^T\left[A-\frac{I-C}{n+1}\right],
\qquad \delta_{11}\ne0.
\]

First, there exists a nonzero left weight \(r=(1-t)^np(t)\), \(\deg p\le3\), carried at order five on stages 1–5. Indeed, take the left words of length at most three and kill stages 6–11. If every resulting exact weight were zero, the rank count would give \(\dim D_3\le6-4=2\). But the orbit of \(\delta^T\) through two letters has dimension at least three, by the invariant-subspace argument in the proof of B. [Rank lemma and diagonal moment classification](../analysis/proof/NOTES.md)

Now let \(v\) be a combination of right words of length at most two, with exact polynomial \(h\in t\mathbb P_2\), and suppose \(v\) vanishes through stage 6. Write \(H_j=L(J^jh)\). I claim that if \(h\ne0\), necessarily
\[
H_3=H_4=0. \tag{1}
\]

If \(H_4\ne0\), the five-stage tail proof for B applies on stages 7–11, with precisely the same word budget. Its ratio argument excludes \(H_3H_4\ne0\). If \(H_3=0\), its first recurrence gives
\[
(1-c_7)H_j=(\theta+n+j+1)H_{j+1},\qquad 0\le j\le3.
\]
At \(j=3\) this fixes \(\theta=-n-4\). The other equations then give \(H_1=H_2=H_3=0\), whether \(c_7=1\) or \(c_7\ne1\). This would make \(h/t\in\mathbb P_2\) orthogonal to \(\mathbb P_2\) for the positive measure \(t(1-t)^{n+1}\,dt\). Thus \(H_4=0\). [Five-stage tail recurrence](right-cut-proof-B.md)

If \(a_{11,10}\ne0\), \(H_4=0\) forces \(A^3v\) to live entirely on stage 11. Then \(c_{11}H_3=L(tJ^3h)=H_3\), so \(H_3=0\).

If \(a_{11,10}=0\) and \(H_3\ne0\), every nonzero three-edge path from \(v\) has stages \(7,8,9\) as its first three vertices. Inserting \(C\) in each of those positions gives \(c_7H_3,c_8H_3,c_9H_3\). Each exact value equals \(H_3\), since \(H_4=0\). Thus \(c_7=c_8=c_9=1\). But then \(b^TA(I-C)\) is supported on stages 1–6 and gives a point of \(\mathrm{Sp}_{n+2}(6,6)\), which is empty. This proves (1).

Consequently \(h/t\) must be proportional to the monic quadratic orthogonal for \(t(1-t)^m\,dt\), \(m=n+3\). It is
\[
t^2-\frac{6}{m+5}t+\frac{6}{(m+4)(m+5)}. \tag{2}
\]
On the other hand, the left weight \(r\) above annihilates \(h,th,Jh\). The \((5,5)\) classification gives sparse moments supported in \(\{1,2\}\) or \(\{1,4\}\), or geometric moments at \(x\ne0\). Both sparse supports are impossible because all three coefficients of \(h\) are nonzero. In the geometric case, \(h(x)=Jh(x)=0\), so \(h/t\) has roots \(x,x/2\). For roots in that ratio, their product is \(2/9\) times the square of their sum. Substitution into (2) gives \(m=-1\).

We have proved
\[
\boxed{v_{2:6}=0,\quad |w|\le2\quad\Longrightarrow\quad h=0.} \tag{3}
\]

## 2. The middle two stages must coincide and must be coupled

By the same dimension argument as in \(A'\), there is a right combination of length at most two with nonzero exact polynomial \(h\) that vanishes through stage 5. Fix one. By (3), \(v_6\ne0\).

On the left, the rows of length at most two span five dimensions and restrict isomorphically to stages 7–11. Here are the details. Their exact weights span \((1-t)^n\mathbb P_2\), of dimension three. A row vanishing on 7–11 would carry such a weight at \((6,6)\), where the six-stage classification excludes every nonzero quadratic weight. With exact weight zero, irreducibility of the leading six-stage block makes the row itself zero on stages 2–6. Thus restriction is injective. The full row dimension is at least five because the three exact weights are distinguishable by their moments and the defect orbit through one letter supplies two independent zero-weight rows.

Choose the unique such row \(u^T\) with \(u_7=1\) and \(u_{8:11}=0\). Write its weight as \((1-t)^n q(t)\), \(\deg q\le2\). We need \(q\ne0\). By (3), \(c,Ac,Cc\) are independent on stages 2–6: any dependence would have zero exact polynomial and hence be a multiple of \(Ac-Cc/2\), whose stage-2 entry is nonzero. On the irreducible seven-stage prefix, the right-word span therefore has dimension at least three at length one and reaches all six effective coordinates by length four. A zero-weight \(u\) would annihilate that entire span, contrary to \(u_7=1\).

The supports of \(u,v\) overlap only on **stages 6 and 7**. The exact operator identity \(tJ-Jt=J^2\) gives
\[
u^T(CA-AC-A^2)v=0.
\]
On this two-stage overlap \(u^TA^2v=0\). Hence
\[
(c_7-c_6)a_{76}u_7v_6=0. \tag{4}
\]

Suppose \(a_{76}=0\). Then \(u^TA\) is supported on stages 1–5 and carries a nonzero weight in \((1-t)^{n+1}\mathbb P_2\). The five-weight list used in \(A'\) forces \(h\) to be a monomial or proportional to \(t(t-x)(t-x/2)\), with \(x\) a real Gaussian node. Meanwhile \(Av\) lives on the last four stages, with exact polynomial \(Jh\). In the cubic case,
\[
Jh=\tfrac14t^2(t-x)^2
\]
after normalizing \(h\). Thus in every case \(Jh\) can be scaled to a nonnegative, nonzero polynomial. Its second and third integrated moments are strictly positive. The four-stage tail argument of \(A'\) would then give
\[
L\big((t-c_8)Jh\,z\big)=0\qquad(z\in\mathbb P_2).
\]
Taking \(z=t-\overline{c_8}\) contradicts positivity. [Four-stage tail lemma](right-cut-proof.md)

We conclude from (4) that
\[
\boxed{a_{76}\ne0,\qquad c_6=c_7=:y.}
\]

## 3. The remaining equations have only two unknowns

Since the two middle nodes agree, \(u^T(C-yI)\) is supported on stages 1–5 and \((C-yI)v\) on stages 8–11. Their exact weight and polynomial are, respectively,
\[
(1-t)^np(t),\qquad g(t)=(t-y)h(t),
\qquad p(t)=(t-y)q(t).
\]
The two-stage overlap also gives \(u^TA^2v=0\). Thus
\[
p(y)=0,\qquad L(qJ^2h)=0. \tag{5}
\]

Put \(G_j=L(J^jg)\). The four-stage tail gives the following exhaustive alternatives.

| Case | Necessary scalar conditions |
|---|---|
| \(G_2G_3\ne0\) | \(L((t-c_8)g\,z)=0\) for all \(z\in\mathbb P_2\) |
| \(G_2=0,\ G_3\ne0\) | \(G_1=G_2=0\) |
| \(G_3=0,\ a_{11,10}\ne0\) | \(G_2=G_3=0\) |
| \(G_3=0,\ a_{11,10}=0\) | \(G_2=0\) or \(y=1\) |

For the second row, the \(A'\) recurrence at \(j=1\) gives \((1-c_8)G_1=0\). If \(G_1\ne0\), its equations at \(j=0,2\) give incompatible values of \(\theta\). The third row follows by the last-stage argument in step 1. For the last row, if \(G_2\ne0\), every two-edge path from stage 8 or later goes through 8 and 9. Inserting \(C\) gives \(c_8=c_9=1\). Now \(b^TA(I-C)\) gives a point of \(\mathrm{Sp}_{n+2}(6,7)\), whose endpoint theorem forces \(c_7=y=1\).

These four alternatives exclude every monomial \(h=t^d\). In the first case take \(z=(t-\overline{c_8})(t-\bar y)\). In the two double-zero cases, \(g=t^d(t-y)\) has at most one zero integrated moment by the beta-integral formula from B. In the last case \(y=1\) gives \(G_3\ne0\).

It remains to list the nonmonomials. Let \(m_j=L(pt^j)\). Since the five-stage weight annihilates \(h,th,Jh\), the diagonal classification leaves the following three families, up to independent nonzero scalings of \(p\) and \(h\).

| Family | \((m_1,m_2,m_3,m_4)\) | \(h\) |
|---|---|---|
| Geometric | \((1,x,x^2,x^3)\) | \(t(t-x)(2t-x)\) |
| Only \(m_4\) nonzero | \((0,0,0,1)\) | \(t(t-x)\) |
| Only \(m_1\) nonzero | \((1,0,0,0)\) | \(t^2(t-x)\) |

For each row, the four moments uniquely determine the cubic \(p\). **Only \(x\) and the common middle node \(y\) remain.**

## 4. Exact elimination at \(n=1\)

I computed a Gröbner basis over the rationals for each of the three families and each of the four tail alternatives. **All twelve bases are \(\{1\}\).** The following is the complete calculation. Here \(H_j=L((1-t)^jg)\) differs from \(G_j\) by a nonzero scalar, so it has exactly the same zeros.

```python
import sympy as s

t, x, y = s.symbols("t x y")

# L(t^k) for n = 1
def M(k):
    return s.Rational(1, (k + 1) * (k + 2))

def L(f):
    return sum(a * M(k) for (k,), a in s.Poly(f, t).terms())

def J(f):
    return s.integrate(f, t)  # polynomial primitive with zero constant

moment_matrix = s.Matrix(4, 4, lambda i, j: M(1 + i + j))
families = [
    ([1, x, x**2, x**3], t * (t-x) * (2*t-x)),
    ([0, 0, 0, 1],       t * (t-x)),
    ([1, 0, 0, 0],       t**2 * (t-x)),
]

for moments, h in families:
    coeff = moment_matrix.inv() * s.Matrix(moments)
    p = sum(a * t**i for i, a in enumerate(coeff))
    # This equals p/(t-y) under the first equation p(y)=0.
    q = s.div(p - p.subs(t, y), t-y, t)[0]
    common = [p.subs(t, y), L(q * J(J(h)))]

    g = (t-y) * h
    I = [L(t**j * g) for j in range(4)]
    H = [L((1-t)**j * g) for j in range(4)]
    tails = [
        [I[0]*I[2] - I[1]**2, I[1]*I[3] - I[2]**2,
         I[0]*I[3] - I[1]*I[2]],
        [H[1], H[2]],
        [H[2], H[3]],
        [H[3], y-1],
    ]
    for tail in tails:
        basis = s.groebner(common + tail, y, x, domain=s.QQ,
                           order="grlex")
        assert list(basis) == [1]
```

The three minors in the first tail case are necessary because \(I_{j+1}=c_8I_j\) for \(j=0,1,2\). The calculation uses no divisions by \(x\), \(y\), moment values, or tableau entries, so it also covers their degenerate values.

This contradicts \(c_{11}\ne1\) and proves **\(F(1,8,11)\)**. For a hypothetical point of \(\mathrm{Sp}_0(9,12)\), peeling once now gives \(c_{11}=1\), while B gives \(c_{12}=1\). The two equal endpoints reduce it to \(\mathrm{Sp}_1(8,10)\), which is empty. [Final lower-bound reduction](../analysis/lower_bound/NOTES.md)
