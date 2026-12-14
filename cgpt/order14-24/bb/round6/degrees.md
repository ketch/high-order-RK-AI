# A degree bound using the two distinguished lines

This argument is independent of inverse interpolation. It bounds the total number of source points on the normalization passing the opposite trace. All isolated candidates with good ranks are covered, including those represented using a later affine pivot. It uses the [B–B reductions](../README.md), the [component argument](../first-pivot-proof.md), [round four](../../round4.md) and the intrinsic pole estimate in [this round](README.md).

| Source | Opening degree at most | $\deg f$ at most | $\deg u$ at most | Trace zeros at most |
|---|---:|---:|---:|---:|
| Iβ | 12 | 540 | 1020 | 12600 |
| IIα | 12 | 540 | 1020 | 12600 |
| Ordinary IIβ | 87 | 3915 | 7395 | 91350 |

Here $u=D_z f+s f$ is the *other vector*, not a scalar cofactor. Degrees of projective vectors are degrees of pullbacks of a hyperplane, including any covering degree. All bounds count isolated intersections on the indicated open charts. An effective zero-dimensional part cannot exceed the top intersection number of globally generated equations. One way to see this is to perturb to general sections. At isolated zeros on the smooth open chart, positive local intersection multiplicities are conserved. Any other contributions to the general intersection are nonnegative. We apply this to divisors, to a pulled-back diagonal in projective space (move one factor by a general projectivity), and to matrix rank conditions as explained below.

## The local condition costs degrees 45 and 85

Use the projective closure of the graph of the three opening parameters and their moment line, and let $a$ be its hyperplane class from the moment line. The linear six-moment inverse identifies this with the class from $[f]\in\mathbb P^5$. For Iβ and IIα one can free the lowest physical moment and take the cone over the graph of the five higher moments, keeping the base parameters. Use the projective bundle of lines in the sum of the tautological high-moment line and a fixed one-dimensional space. Two different normalizations of the high moments give the same bundle. The opening degrees below bound $\int a^3$, with parameters retained. Add an independent $[u]\in\mathbb P^5$ of hyperplane class $b$.

Use the two matrices
$$
 [\,f,\ u,\ tf',\ f'(0)K'-f'\,]\quad\text{in }V_6,\qquad
 [\,u,\ tu,\ Jf\,]\quad\text{in }V_7/\langle K\rangle .
$$
Their necessary ranks are at most 3 and 2. Indeed $u=D_z f+s f$ and $(t-y)u=\beta Jf-yu'(0)K$. At a physical point the first matrix has independent columns $f,u,f'(0)K'-f'$. Otherwise the row of $\mathcal H$ belonging to $f$ would vanish. In the second matrix $u,Jf$ are independent modulo $K$ by the four-row rank. Thus the coefficients of the two relations recover $z,y$ uniquely, and after choosing representatives also $s$ and the scalar multiplying $Jf$. Conversely the two dependencies with these independent columns give the local equations. The coefficient of $K$ in the second one follows from the linear term. In particular the physical curve is locally an expected-dimensional component of this incidence. On the ordinary IIβ opening the three parameters recover the same moment line, and normalizing the remaining affine rows is valid on *any* nonzero pivot. The preceding finiteness and component results ensure no higher-dimensional local component on the physical open set.

The two maximal-minor conditions have classes in the expected codimensions
$$
 A=10a^3+6a^2 b+3ab^2+b^3,\qquad
 B=5b^4+4ab^3+3a^2b^2+2a^3b+a^4.
$$
For clarity these are the complete homogeneous polynomials $h_3(a,a,a,b)$ and $h_4(b,b,a)$. To verify the bound even with excess components, adjoin a kernel line in the direct sum of the negative column bundles for each matrix. Impose six scalar equations on each line. Each is a section of the dual tautological line bundle, generated since the dual column bundles are generated. Pushing down the sixth powers by the projective bundle formula gives exactly $A$ and $B$. At a physical point both kernel lines are unique. A general extra hyperplane from $f$ or $u$ cuts each nonconstant map in the open set, so the respective degrees are bounded by the coefficients of $a^3b^5$ in $aAB$ and $bAB$, times the opening degree $d$. These coefficients are $45$ and $85$.

Now $W$ has Plücker degree at most $\deg f+\deg u$. The opposite plane is the annihilator of $f,u,tf,Jf$ by the integrated identity for $D_z f$, so it has Plücker degree at most $3\deg f+\deg u$. The determinant of $\mathcal H$ therefore has at most $4\deg f+2\deg u$ zeros. Its local order bounds the pole order of $\tau$ by three times that order. This gives
$$
 \deg(\tau)_\infty\le 3(4\cdot45+2\cdot85)d=1050d.
$$
The nonzero trace witnesses on the respective rational irreducible curves show that this bounds the zero count too. An ordinary physical point on a later pivot is on a curve of the local equations by the dimension count in round four. Only finitely many local points miss the first pivot, and the moving component is birational to the degree-612 curve. On the normalization the plane maps agree with the local ones wherever the displayed ranks hold. Thus no separate assumption excluding a finite exceptional locus is needed in this count.

## The five-moment surface

In the two simpler cases the high moments are
$$
 (p_1(q),c p_2(q),c^2p_3(q),c^3p_4(q),c^4p_5(q)).
$$
Use the primitive polynomials in [backward.py](../backward.py), with $q$ the opening parameter. For IIβ take $q=k$ and instead use the five differences of consecutive physical moments $h_j=m_{j+1}-X m_j$, where $X$ is now the physical opening node. They have this same shape with
$$
 p_j(q)=\frac{q^{j-1}-q^2(6q^2-15q+10)}{q-1}.
$$
These are the IIα high moments up to the five nonzero constant multipliers $j+1$. These formulas only need to hold on a dense open chart to compute the graph degrees.

In all three cases the entries homogenize to bidegree $(3,4)$ on $\mathbb P^1_q\times\mathbb P^1_c$. Two general sections have intersection number 24. They have no fixed divisor, as $p_1,p_5$ are coprime of degree three. Subtract at least three at the three distinct roots of $p_1$ on $c=0$ and at least one at the nonzero root of $p_5$ on $c=\infty$. At $q=0,c=\infty$, put $r=1/c$. The five entries belong to $(r^4,qr^3,q^2)$. Both sections have multiplicity at least two there. Blow up once in the chart $q=rw$ and remove the common order two. The resulting sections belong to $(r^2,r^2w,w^2)$, giving at least another four in addition to the first four. Equivalently all entries have weighted order at least four with weights $(2,1)$ for $(q,r)$. Substitution $q=v^2$ doubles local intersection length and gives ordinary order at least four for both sections, hence length at least eight downstairs. Thus the moving self-intersection is at most $24-3-1-8=12$. For Iβ and IIα freeing the low moment preserves this degree, by projecting three general hyperplanes from the vertex of the cone to two on the high-moment graph.

## Including the extra node in IIβ

On the graph surface of the five differences retain the map $[1:c:Y]$, where $Y=kc$. Write $H,G$ for the hyperplane classes from the five differences and the node triple, respectively. We have $H^2\le12$ and $HG\le7$, the latter by intersecting $(3,4)$ with $(1,1)$. Resolving both rational maps only subtracts common base contributions.

For the opening degree take the physical six-moment line in a general plane $\mathbb P^2\subset\mathbb P^5$, of class $M$ on this plane. Let $X$ range over $\mathbb P^1$ of class $Z$. The five differences in homogeneous form have class $M+Z$ and never vanish together on this product. The possible lines of simultaneous vanishing form the rational normal curve, missed by the general plane. Equality to the prescribed five-difference line is the pullback of the diagonal of $\mathbb P^4\times\mathbb P^4$, with class
$$
 \sum_{i=0}^4(M+Z)^i H^{4-i}.
$$
The additional integrated opening row
$$
 4m_6-(9c+6Y)m_5+(5c^2+15cY)m_4-10c^2Y m_3=0
$$
has class $M+3G$ after homogenization. Where the ordinary opening is defined with nonzero difference vector and nonvanishing opening coefficient, these conditions recover exactly the moment line by the original recurrence. Thus each point counted by three general hyperplanes on the ordinary graph is isolated here. A general triple avoids the graph boundary, of dimension at most two. Extracting $M^2 Z$ from the product gives $2H^2+9HG\le87$. This finishes the bound.
