# Why order five needs six explicit stages: where the diagonal matrix C enters

This note is mainly explanation. It answers the question in `cgpt/rk-realization.md`: which step of the order-five
barrier forces more stages than the dimension visible in the prescribed data, and which feature of a tableau is
responsible? Labels: **[P]** proved here, **[E]** computed exactly by `check_order_five.py`
(`python3 check_order_five.py`, a few seconds), **[Q]** quoted from a source that I read.

**Answer.** The extra stage comes from two defects that are zero in the exact polynomial model but cannot both
vanish in a tableau: a column defect $z=Ac-\frac12Cc$, and its counterpart for rows. All the proofs below use the
diagonality of $C$ for just two things: to rule out a Jordan block at node 0 (at five stages, through
$C_{22}=c_2\ne0$), and to rule out one at node 1 (through $C_{54}=0$ once $c_4=1$; in the textbook proof and in
Zhang's, only after $c_5=1$ is also known). If $C$ is only lower triangular, five stages suffice, and every five-stage solution has a nontrivial
Jordan block of $C$ at node 0 or at node 1. One block of size two (one merged pair of nodes) is enough.

## 1. Setting

$K$ is a field of characteristic 0, $A\in K^{s\times s}$ is strictly lower triangular, $\mathbf 1$ is the all-ones
vector, $c=A\mathbf 1$, $b$ is the output row, and $Y=I-C$. A *word* is a product of letters $A,C$. In the exact model, $A$ is
$Jf(t)=\int_0^tf$, $C$ is multiplication by $t$, $\mathbf 1$ is the polynomial 1, and $b$ is $\ell(f)=\int_0^1f$.
The *caterpillar conditions* of order $p$ say that $b\,w\mathbf 1$ has its exact value for all words $w$ of length
at most $p-1$.

- **Genuine problem:** $C=\operatorname{diag}(c)$.
- **Relaxed problem:** $C$ is lower triangular with $C\mathbf 1=A\mathbf 1$.

Lower triangular changes of basis act on the relaxed problem (with $\mathbf 1$ replaced by a vector with nonzero
first entry). $C_{ii}$ is unchanged by them, and I call it the $i$-th *node*. In the genuine problem $C_{ii}=c_i$; in the relaxed
problem $c_i=\sum_jC_{ij}$ can differ from $C_{ii}$, and that is the whole difference. At $s=5$ the tall tree gives
$b_5a_{54}a_{43}a_{32}a_{21}=1/120$, so $c_2=a_{21}\ne0$ in both problems.

**The model of dimension $p$** [Q: Zhang, `canonical-rk-realization/CONTEXT-MATRIX-COMPLETIONS.md`; E for
$p\le8$]. On $K[t]/(t^p)$ take $A=J$, $C=t\,\cdot$ and $b=\ell$. All conditions through order $p$ hold, $A$ is strictly lower
triangular in the basis $1,t,\dots,t^{p-1}$, and $C$ is lower triangular and nilpotent. So no argument that uses
only triangularity and the prescribed weights can prove more than $s\ge p$.

**A single Hankel block.** The claim in `cgpt/rk-realization.md` is correct [P]. Let every prefix contain at least $a$ letters $A$, every
suffix at least $d$, and let $V$ be the longest suffix length. A suffix of length $j$ gives a multiple of $t^j$ with $d\le j\le V$, so
the rank is $r\le V-d+1$. The longest suffix meets every prefix within the order, so $1+V+a\le p$. Hence
$a+d+r\le p$. Exhaustive computation for $p\le7$ gives a maximum of exactly $p$ [E]. Zhang's
`CONTEXT-MATRIX-RANK.md` proves, for all trees, that the rank alone is at most $\lceil p/2\rceil$ (the same maximum
occurs for words, $p\le7$ [E]). The shift $a+d$ from strict triangularity raises this to $p$. His
`CONTEXT-MATRIX-COMPLETIONS.md` is stronger than the single-block statement: the model above satisfies *all*
prescribed entries at once, so combining blocks does not help either unless one uses diagonality.

## 2. Three proofs, line by line

The last column says what remains true for a lower triangular $C$ [E: the identities were checked with symbolic entries;
the formulas in T5 and Z4 assume $C_{44}=C_{55}=1$].

**Textbook proof** (Hairer–Nørsett–Wanner I, Thm. II.5.1, with Lemmas 1.4–1.5 [Q]), following Butcher 1965.

| Line | Uses | Lower triangular $C$ |
|---|---|---|
| T1. The rows $bA$, $bAC$, $g=bA^2-\frac12bAY$ times the columns $c$, $Cc$, $z$ give a matrix of rank 2 whose last row and column vanish | caterpillar conditions, $A,C$ triangular | holds |
| T2. $z_2=-c_2^2/2\ne0$ | **diagonality, first use** | $z_2=-\frac12C_{22}c_2$, zero if $C_{22}=0$ |
| T3. So $g=0$ on stages 2–4, and $g_4=-\frac12b_5a_{54}(1-c_4)$ gives $c_4=1$ | triangularity | holds for $C_{44}$ if $z\ne0$ |
| T4. The same with $g'=(bA-bY)(C-c_5I)$ gives $c_5=1$ | triangularity | holds for $C_{55}$ if $z\ne0$ |
| T5. $bYA^2c=0$, since $A^2c$ lives on stages 4, 5 and $bY$ vanishes there; the exact value is $1/120$ | **diagonality, second use** | $bYA^2c=-b_5C_{54}(A^2c)_4$, no contradiction |

Butcher's 1965 proof (Lemmas 9, 10, 6) has the same structure. The case $c_2=0$ is removed by a reduction of the
tableau (Lemma 5), and the weights $b_j(1-c_j)$ replace T5; they are already used in Lemma 10, where stage 4 is
dropped because $c_4=1$. Butcher's 2009 proof (Thm. 5) replaces T1–T4 by one matrix. The rows
$bA^2$, $b(C-c_5I)A$, $b(C-c_5I)(C-c_4I)$ live on stages $\le3$ and the columns $Ac$, $(C-c_2I)c$ on stages $\ge3$, so
their product has rank at most 1. This gives $c_2=0$ or $c_4=c_5=1$, and it holds for triangular $C$ with $C_{ii}$ in place
of $c_i$. Diagonality enters only when these two alternatives are excluded, exactly as in T2 and T5.

**Zhang's sparse proof** of $s\ge p+1$ (`erk-near-order-absolute-output-path/exact-ring-corollary-short.md` [Q]), at $p=5$.

| Line | Uses | Lower triangular $C$ |
|---|---|---|
| Z1. Products $PQ=JL$ of four scalars, each a single path through one stage | triangularity | holds |
| Z2. Exact values give $c_2(c_4-1)=0$, $c_3(c_5-1)=0$, $c_2(c_5-1)=0$ | caterpillar conditions | holds for $C_{ii}$ |
| Z3. $c_2=a_{21}$ is invertible, so $c_4=c_5=1$ | **first use** | fails if $C_{22}=0$ |
| Z4. $b(C-I)A^3\mathbf 1=0$, but the exact value is $-1/120$ | **second use** | equals $b_5C_{54}(A^3\mathbf 1)_4$ |

**The dimension count** (`cgpt/caterpillar-three-halves-bound.md`, after Zhang), written out for $p=5$. Put

$$E_2=\langle\mathbf 1,c,Cc,Ac\rangle,\quad h_1=bA-bY,\quad h_2=2bYA-bY^2,\quad V_1=\langle h_1,h_1A,h_1Y,h_2\rangle .$$

**Lemma [P].** Let the caterpillar conditions of order 5 hold with $A$ strictly lower triangular, $C$ lower
triangular and $C\mathbf 1=A\mathbf 1$. Suppose $C$ is *semisimple at 0 and at 1*: $\ker C^2=\ker C$ and
$\ker Y^2=\ker Y$. Then $s\ge6$. In particular this holds for $C=\operatorname{diag}(c)$.

*Proof.* Deleting the stages after the last nonzero entry of $b$ preserves every condition. It also preserves
semisimplicity, because it passes to a quotient by a $C$-invariant subspace. So let $b_s\ne0$. If $X$ is $C$ or $Y$,
there is a polynomial $X^\dagger$ in $X$, without constant term, with $XX^\dagger X=X$. For diagonal $X$ it inverts
the nonzero entries. It is lower triangular, so $X^\dagger A$ and $AX^\dagger$ are nilpotent.

1. *$V_1E_2=0$.* We have $\ell(Jf)=\ell((1-t)f)$ and $2\ell((1-t)Jf)=\ell((1-t)^2f)$, and every word that occurs has
   length at most 4.
2. *$z\ne0$.* Since $c=C\mathbf 1$, we have $C^\dagger Cc=CC^\dagger C\mathbf 1=c$. If $Ac=\frac12Cc$, then
   $c=2C^\dagger Ac$. Nilpotency gives $c=0$, contradicting $bc=\frac12$. (**First use**: $C^\dagger Cc=c$. For diagonal $C$ this is T2: at the first
   $j$ with $c_j\ne0$, $z_j=-c_j^2/2$.)
3. *$\dim E_2=4$.* Let $\alpha\mathbf 1+\beta c+\gamma Cc+\delta z=0$. The first entry gives $\alpha=0$. Since
   $bz=bCz=0$, applying $b$ and $bC$ gives $\frac\beta2+\frac\gamma3=0$ and $\frac\beta3+\frac\gamma4=0$, so
   $\beta=\gamma=0$. Then $\delta=0$ by step 2.
4. *If $U$ is a space of rows with $UA\subseteq U$, $UY\subseteq U$, $U\mathbf 1=0$, then $h_2\notin U$.* Let $w=bY$ and
   suppose $h_2=2wA-wY\in U$. Multiplying by $Y^\dagger$ gives $w=wYY^\dagger\equiv2wAY^\dagger$ modulo $U$. Iterating,
   nilpotency gives $w\in U$, but $w\mathbf 1=\frac12$. (**Second use**: $wYY^\dagger=w$, that is, $bYYY^\dagger=bY$.)
5. *Case $h_1\ne0$.* If $\dim V_1=1$, then $U=V_1=\langle h_1\rangle$ contains $h_1A,h_1Y,h_2$, and $U\mathbf 1=0$ by
   step 1, contradicting step 4. So $\dim V_1\ge2$ and $s\ge\dim E_2+\dim V_1\ge6$.
6. *Case $h_1=0$.* Step 4 with $U=0$ gives $h_2\ne0$. The last entry of $h_1$ is $-b_s(1-C_{ss})$, so $C_{ss}=1$ and
   $Ye_s=Ae_s=0$, where $e_s$ is the last unit vector. Hence $h_2e_s=0$. Also $e_s\notin E_2$: if
   $e_s=\alpha\mathbf 1+\beta c+\gamma Cc+\delta z$, then $\alpha=0$, and applying $b,bC,bC^2$ gives
   $b_s=\frac\beta2+\frac\gamma3=\frac\beta3+\frac\gamma4=\frac\beta4+\frac\gamma5$. Differences give $\beta=\gamma=0$, so $b_s=0$,
   a contradiction. So $h_2$ annihilates a space of dimension 5, and $s\ge6$. $\square$

The polynomials of degree at most 2 have dimension 3. This is the part of $E_2$ visible in the data. The count
gains one dimension from $z$ (first use) and two from the rows, or one from the rows and one from $e_s$ (second
use). It is sharp for genuine (5,6) methods [E]: Kutta–Nyström ($c_6=\frac45$) has $4+2=6$, and
Dormand–Prince ($c_6=1$, $h_1=0$) has $4+1+1=6$.

**What fails in $K[t]/(t^5)$.** There $c=t$ and $z=J t-\frac12t\cdot t=0$, because the node $C_{22}$ is 0 although
$c_2\ne0$. So T2, Z3 and step 2 fail, and $\dim E_2=3$.

## 3. All solutions of the relaxed problem at $p=s=5$

**Normal form [P].** By the tall tree, the vectors $k!A^k\mathbf 1$, $0\le k\le4$, form a basis adapted to the
triangular structure. In this basis $A=J$, $\mathbf 1=1$ and $b=\ell$ on $K[t]/(t^5)$. Nothing remains to be
normalized, so equivalence classes of solutions correspond one-to-one to matrices $C$.

**Result [E].** The nodes are $(0,c_2,c_3,c_4,c_5)$ (now $c_i:=C_{ii}$), and they determine $C$:

$$C=\begin{pmatrix}0\\1&c_2\\0&1-\frac52c_2&c_3\\0&\frac56c_2&1-\frac53c_3&c_4\\0&\frac58c_2&\frac5{12}c_3&1-\frac54c_4&c_5\end{pmatrix},
\qquad c_2(c_4-1)=c_2(c_5-1)=c_3(c_5-1)=0 .$$

These conditions are necessary and sufficient. The three equations are exactly Z2, so Zhang's path identities, together
with the words that contain a single $C$, are all of the caterpillar conditions here. The solutions form three planes,
and on each of them the count of Section 2 adds up to 5, not 6 (values at generic points):

| Plane | Nodes | $z$ | $\dim E_2+\dim V_1+[e_5]$ | Generic nontrivial Jordan blocks |
|---|---|---|---|---|
| I | $(0,0,0,x,y)$ | $0$ | $3+2+0$ | size 3 at 0 |
| II | $(0,0,x,y,1)$ | $0$ | $3+1+1$ | size 2 at 0 |
| III | $(0,x,y,1,1)$ | $\ne0$ | $4+0+1$ | size 2 at 1 |

The model $K[t]/(t^5)$ is the point $x=y=0$ of plane I. Two degrees of freedom remain in each plane.

**No solution has diagonalizable $C$ [P from the result].** If $c_2=0$, the leading $2\times2$ block of $C$ is
$\begin{pmatrix}0&0\\1&0\end{pmatrix}$, and there is a Jordan block at 0. If $c_2\ne0$, then $c_4=c_5=1$, the
trailing block is $\begin{pmatrix}1&0\\-1/4&1\end{pmatrix}$, and there is a Jordan block at 1. These are the two uses of
diagonality in Section 2. It also agrees with the Lemma: only nodes 0 and 1 matter.

**The mildest case is one merged pair [E].** A single Jordan block of size 2, with $C$ otherwise diagonalizable, occurs

- at node 0, for nodes $(0,0,x,y,1)$ with $0,x,y,1$ distinct, and at the three points $(0,0,1,\frac35,1)$,
  $(0,0,\frac35,0,1)$, $(0,0,\frac35,\frac35,1)$, where a repeated node has an extra eigenvector;
- at node 1, for nodes $(0,x,y,1,1)$ with $0,x,y,1$ distinct, and at $(0,1,\frac25,1,1)$, $(0,\frac25,0,1,1)$,
  $(0,\frac25,\frac25,1,1)$.

It never occurs with the only block at another node. So the suggestion from Zhang's constructions is confirmed:
the limit of his five-stage family with nodes $(0,\varepsilon,\frac9{20},\frac35,1)$
(`erk-near-order-three-fixed-stages`) is a point of plane II. In coordinates (value at 0, derivative at 0, values at
$\frac9{20},\frac35,1$) it is

$$A=\begin{pmatrix}0\\1&0\\\frac9{20}&\frac{81}{800}&0\\\frac{11}{45}&\frac1{50}&\frac{16}{45}&0\\\frac{193}{243}&\frac7{54}&-\frac{400}{243}&\frac{50}{27}&0\end{pmatrix},
\quad b=\left(\tfrac8{27},\tfrac1{36},0,\tfrac{125}{216},\tfrac18\right).$$

In method terms, stage 2 evaluates $f'(y_0)f(y_0)$ instead of $f$, and there are four evaluations of $f$. Such methods
are classical: Fehlberg's 1964 method with $m=2$ (HNW I, Table 13.1 [Q]), which uses $y_0',y_0''$ and three evaluations at
$1,\frac35,1$, is the exceptional point $(0,0,1,\frac35,1)$ [E].

**The remaining tree of order 5.** When $\mathbf 1$ is a cyclic vector of $C$, the algebra $K[C]$ supplies a product
of stage vectors, so the one non-caterpillar condition $b\,(Ac\cdot Ac)=\frac1{20}$ makes sense. It is automatic on planes I and II
(where $\mathbf 1$ is cyclic), because $z=0$ [P]. On plane III it fails in general, for example at $(0,\frac14,\frac12,1,1)$. On plane III,
$\mathbf 1$ is cyclic exactly when $(5x-2)(10xy-5x-5y+3)\ne0$. At such points with $x\ne0$ the condition holds exactly
when $y=\frac25$ or $40xy-15x-15y+6=0$, for example at $(0,\frac14,\frac25,1,1)$ [E].

**Other orders [E, $3\le p\le7$].** At $s=p$, $C$ is again determined by its nodes, and the remaining conditions are
exactly $c_i(c_j-1)=0$ for $2\le i$, $i+2\le j\le p$. At $p=4$ this is $c_2(c_4-1)=0$, which diagonal $C$ can satisfy.
In the examples computed at $p=6,7$ with nodes $0^h,x,y,1^k$, $h+k=p-2$, $h,k\ge1$, the nilpotent part of $C$ has rank $p-4$.

## 4. What the count gives at higher orders

The general count is $s\ge\lceil3p/2\rceil-2$ for $p\ge5$ [Q: the three-halves note; checked independently in `realization/checks/CHECK_THREE_HALVES.md`].

| $p$ | 5 | 6 | 7 | 8 | 9 |
|---|---|---|---|---|---|
| count | 6 | 7 | 9 | 10 | 12 |
| minimum | 6 | 7 | 9 | 11 | 13 |

It gives the true minimum at orders 5, 6, 7 and is one short at 8 and 9. The lower bound at 8 is due to Butcher 1985 (cited, not read for this note), and the one at 9 is from
`writeup/proof/proof.tex` (every field of characteristic 0). So at orders 5–7 the two endpoint
defects explain every extra stage; at orders 8 and 9 something more is needed.

## 5. Credit, and what I did not find elsewhere

- **Butcher** (1965, 2009) for the original arguments; the textbook proof follows him.
- **D. K. Zhang's repository** (`dzhang314/RKResearch`, under `ai-generated/research/`; AI-generated, not peer reviewed) has priority for the sparse proof, the model of
  dimension $p$, the algebra viewpoint, and the observation that a bound above $p$ must use the coordinatewise product. His
  `clock-localized-tail/README.md` uses nearly the same normal form for a vector supported at one node, derives the same type of equations
  $x_i(x_j-1)=0$, and gets its contradiction from diagonalizability in a leading and a trailing block. His
  `erk-near-order-contiguous-clock-sharp-even` proves the approximate version of $c_i(c_j-1)=0$, $j\ge i+2$, for real tableaux and every $p\ge4$, and
  `erk-near-order-balanced-hermite-confluent` constructs solutions on $K[X]/(X^r)\times K\times K[Y]/(Y^{r'})$.
- **Verner** (1996, Sec. 2–4 [Q]) sets $q^k=AC^{k-1}\mathbf 1-\frac1kC^k\mathbf 1$ (so $q^2=z$), replaces the non-quadrature conditions by
  equivalent conditions that $b$ times a left polynomial in $A,C$ is orthogonal to a right one built from the $q^k$, and uses these
  orthogonality relations, with a basis of a null space, to construct 7,8 and 8,9 pairs. This is the relation $V_1E_2=0$ in
  spirit. The introduction cites Butcher's lower bounds. We found no proof of a stage lower bound;
  the only dimension statement we found is that the null space used in the construction has dimension $p-3$ (Sections 1–3 and the
  start of 4 read; the rest searched by keyword).

I did not find the following in the sources above (a keyword search of Zhang's repository and the papers cited, not a full
literature search, so this is not a claim of novelty): the complete solution of the relaxed problem at $p=s=5$ and its
Jordan types; the form of the Lemma that needs semisimplicity only at 0 and 1; the line-by-line observation that
the proofs use diagonality in the same two ways; and the place of Fehlberg's method in plane II.
