# A three-halves stage bound from rooted caterpillar conditions

Let $K$ be a field of characteristic zero, $A\in K^{s\times s}$ strictly
lower triangular, $c=A\mathbf1$, and $C=\operatorname{diag}(c)$. Put
$Jf(t)=\int_0^t f(x)\,dx$ and $\ell_m(f)=\int_0^1(1-t)^m f(t)\,dt/m!$,
with integrals defined on polynomials. A word acts numerically by $A,C$
and formally by $J,t\cdot$.

**Theorem.** Suppose a row $L$ is exact for $\ell_m$, $m\ge0$, on all
word profiles generated from $(\mathbf1,1)$ through word length $p-1$.
Then its last nonzero index $s_*$ satisfies

$$
s_*\ge \left\lceil\frac{3p}{2}\right\rceil-2 \quad(p\ge5),
\qquad
s_*\ge \left\lceil\frac{3p}{2}\right\rceil-1 \quad(p\ge10).
$$

For $m=0$ these are the rooted caterpillar conditions. In the project's
weighted formulation the empty-word condition can be imposed by adjusting
the first weight, since all positive-degree word vectors vanish at stage one.
The moment of $t$ is nonzero, so this preserves the last nonzero index.
Truncating the tableau there preserves every test. We therefore write $s=s_*$.

## 1. Zhang's count with word profiles

Let $\mathcal S_k$ be the span of the pairs generated through length $k$
by $(v,f)\mapsto(Av,Jf),(Cv,tf)$. Put
$E_k=\{v:(v,f)\in\mathcal S_k\text{ for some }f\}$ and
$F_k=\{v:(v,0)\in\mathcal S_k\}$. In particular
$(P(c),P)\in\mathcal S_k$ for $\deg P\le k$. For $q=\lfloor p/2\rfloor$
and $p\ge5$, the following is inequality (1) in
[D. K. Zhang's grade-five proof, revision 3bfc18ab](https://github.com/dzhang314/RKResearch/blob/3bfc18ab/ai-generated/lower-bounds/paid-beta/01-PAID-GRADE-FIVE-SURPLUS.md).

$$
s\ \ge\ \left\lceil\frac{3p}{2}\right\rceil-2+\dim F_q-(q-1). \tag{1}
$$

Here is its derivation for the restricted profiles.

* **Separation.** Every pair $(v,P)$ satisfies $v_1=P(0)$. If
  $(0,P)\in\mathcal S_k$ and $2k\le p$, write $P=tQ$. The tests $LC^a$
  for $0\le a<k$ give $\ell_m(t^{a+1}Q)=0$. The Gram matrix on
  $1,\ldots,t^{k-1}$ for the weight $t(1-t)^m/m!$ has positive rational
  determinant, hence is nonsingular over $K$. Thus $P=0$ and
  $\dim E_k=k+1+\dim F_k$.
* **Forward growth.** $F_1=0$ and $d=Ac-Cc/2\in F_2$. For a diagonal
  matrix $D$, let $D^\dagger$ invert its nonzero entries and leave its
  zero entries zero. If $U$ is invariant under $D,A$, it is invariant
  under $D^\dagger$ by interpolation. If $z$ is supported where $D\ne0$
  and $Dz-\alpha Az\in U$, then $z\in U$. Indeed, modulo $U$ one
  has $z=\alpha D^\dagger A z$, and $D^\dagger A$ is nilpotent.
  A plateau $F_j=F_{j+1}$ for $j\ge2$ makes $F_j$ invariant under
  $C,A$. Taking $D=C,z=c$ gives $c\in F_j$, contradicting separation.
  Taking $U=0$ also shows that $d\ne0$ since $c\ne0$.
  Thus $\dim F_k\ge k-1$ for $1\le k\le q$, and a surplus persists.
* **Reverse rows.** Set $Y=I-C$, $h_1=(m+1)LA-LY$,
  $h_2=(m+2)LYA-LY^2$, $V_0=\langle h_1\rangle$, and
  $V_{j+1}=V_j+V_jA+V_jY+\langle h_2\rangle$. The identity
  $(m+1)\ell_m(Jf)=\ell_m((1-t)f)$, also applied at $m+1$, gives
  $V_j E_q=0$ for $j+q+2\le p$. A plateau would be invariant under
  $A,Y$ and contain $h_2$. The row version of the triangular argument
  with $z=LY,D=Y,\alpha=m+2$ would put $LY$ in the plateau. Every row
  in the plateau annihilates $\mathbf1$, whereas $LY\mathbf1\ne0$.
  Thus $\dim V_j\ge j+\mathbf1_{\{h_1\ne0\}}$ in this range.
* **Parity.** For $p=2q$, add $\dim E_q$ and $\dim V_{q-2}$.
  For $p=2q+1$, use $V_{q-1}$. If $h_1=0$ in the odd case, its
  last coordinate gives $c_s=1$. Now $V_{q-1}$ also annihilates $e_s$,
  by last-column triangularity and $Y_{ss}=0$. If
  $(e_s,P)\in\mathcal S_q$, then $P=tQ$ and
  $\ell_m(t^aP)=L_s$ for $0\le a\le q$. Subtract consecutive equations.
  The Gram matrix for $t(1-t)^{m+1}$ forces $Q=0$, contradicting
  $L_s\ne0$. Thus $e_s$ contributes an extra dimension to the
  annihilator of $V_{q-1}$. This proves (1) in both parities.

## 2. The grade-five surplus

We prove $\dim F_5\ge5$ for an irreducible tableau with separation through
degree five. Irreducibility means that all positive-degree word vectors
span the subspace of vectors zero at stage one. For the stage bound it
suffices to assume irreducibility. The project's redundant-stage lemma
removes a stage dependent on earlier stages
on all positive-degree words and preserves every word test. The first output
coefficient can again be chosen to preserve the constant test. Every leading
block of an irreducible tableau is irreducible.

Suppose $\dim F_5\le4$. Strict growth gives
$\dim F_4=3,\ \dim F_5=4$. For $k=4,5$, restriction gives an isomorphism

$$
F_k \longrightarrow K^{k-1},\qquad v\longmapsto (v_2,\ldots,v_k). \tag{2}
$$

Indeed, on the first $k$ stages the annihilator of the restricted $F_k$
is exactly the project's weight space $W_{k+1}(A_{1:k})$. Subtracting the
polynomial representative $P(c)$ from each word vector with formal value
$P$ gives a spanning set of $F_k$. Annihilating these differences is the
definition of $W_{k+1}$. The weights-above-the-stage-count lemma says that
this space is spanned by $e_1^\top$. Hence restriction onto stages
$2,\ldots,k$ is surjective, and the dimensions give (2).

There is a unique row $u$ supported on stages $2,\ldots,5$ with
$u_5=1$ and $uF_4=0$, by (2) at $k=4$. Thus
$u\in W_5(A_{1:5})$. Put $m_j=u c^j$, with powers taken componentwise.
The project's moment-support proposition on five stages gives the following
alternatives.

1. $m_j=m_{j+1}=0$ for $j=2$ or $j=3$.
2. All four moments are nonzero and geometric. Here the coefficient in the
   project's cut relation is zero, so $uC=c_5u$ on stages $2,\ldots,5$.
   Our choice $u_1=0$ gives this identity on the whole tableau.

### Two consecutive zero moments

For $i=j,j+1$, use (2) at $k=4$ to subtract from $c^i$ a vector in
$F_4$ agreeing with it on the first four stages. The resulting $v_i$
has formal value $t^i$ through degree four. Moreover,
$(v_i)_5=u v_i=u c^i=0$, so both columns vanish through stage five.

Consequently the following two differences belong to $F_5$ and vanish through stage five.

$$
Cv_j-v_{j+1},\qquad Cv_{j+1}-(j+2)Av_{j+1}.
$$

Their formal identities are $t\,t^j=t^{j+1}$ and
$(j+2)Jt^{j+1}=t^{j+2}$. By (2) both differences vanish everywhere.
Thus $v_{j+1}=Cv_j$ is supported where $c\ne0$, and
$v_{j+1}=(j+2)C^\dagger A v_{j+1}$. Strict triangularity forces
$v_{j+1}=0$, contrary to separation and its formal value $t^{j+1}$.

### Geometric moments

Since $uC=c_5u$, the row $u$ annihilates $F_4+CF_4$. It cannot
annihilate $F_5$, by (2) and $u_5=1$. Since $CF_4\subseteq F_5$
and $\dim(F_5/F_4)=1$, this forces $CF_4\subseteq F_4$.
We give the degree-four instance of Zhang's argument excluding this
invariance. It uses only word operations.

Write $U=F_4$ and $F_5=U+Kw$. As $U$ is $C$-invariant, every
projection onto the coordinates at a single abscissa preserves $U$.
Call $x$ represented if there is a row supported at $c=x$ that kills
$U$ and has sum one. There are at least five represented abscissae.
Indeed, the polynomial columns of degree at most four have dimension five
modulo $U$. On each abscissa block they are multiples of its constant
column, whose class is nonzero exactly when that abscissa is represented.

For each represented $x$, choose such a row $\lambda_x$ with smallest
possible last nonzero index $i_x$. We have $i_0=1$. Let $\xi,\eta$ be
the first two nonzero represented abscissae in increasing order of $i_x$,
and put $a_x=\lambda_x A,\ \sigma_x=\lambda_x w$. For $\deg g\le3$,

$$
a_x g(c)=(Jg)(x), \tag{3}
$$

because $Ag(c)-(Jg)(c)\in U$. Moreover
$r=\sigma_\xi a_\eta-\sigma_\eta a_\xi$ kills $U$. For $v\in U$
write $Av=v'+\rho(v)w$ with $v'\in U$, and the two terms cancel.

Any row killing $U$ splits into single-abscissa rows that also kill $U$.
On polynomial columns only the sums of these rows matter. A nonzero sum
on block $x$ would give a normalized row there and therefore requires a
last index at least $i_x$. Since $r$ is supported strictly before
$i_\eta$, it acts on polynomials as a combination of evaluation at
$0$ and at $\xi$. Take $g(t)=(t^2(t-\xi)^2)'$. Then
$g(0)=g(\xi)=0$, while (3) gives

$$
0=r g(c)=\sigma_\xi\,\eta^2(\eta-\xi)^2.
$$

Hence $\sigma_\xi=0$, and $a_\xi$ itself kills $U$. Its support lies
strictly before $i_\xi$, so only evaluation at zero can contribute and
$a_\xi c=0$. But (3) gives $a_\xi c=\xi^2/2\ne0$.
This excludes the geometric case and proves the surplus.

For $p\ge10$, separation holds through grade five. Forward growth now
gives $\dim F_q\ge q$, and (1) proves the stronger bound. In particular,
orders $10,11,12,13,14,15$ require at least $14,16,17,19,20,22$
stages respectively.

## Dependencies

The count (1) and the exclusion of $C$-invariance are Zhang's arguments.
The replacement for the componentwise defect square is the application of the
five-stage weight classification to $u$, followed by the two case arguments
above. The project ingredients are the redundant-stage, weights-above-the-stage-count,
cut-relation, geometric-moment and moment-support results in
[the stage-bound manuscript](../writeup/proof/proof.tex). The weight and
diagonal-block results have Lean counterparts (`lemW`; `diag_supp` for the moments, and
`geom_step` with `cut_vec` for $uC=c_5u$) in
[Weight.lean](../lean/RKBound/P2/Weight.lean) and
[Diag.lean](../lean/RKBound/P2/Blocks/Diag.lean). The combined proof here
is a mathematical proof on paper.
