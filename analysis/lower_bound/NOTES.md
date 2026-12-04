# Lower-bound analysis: working notes (lower bound analyzer, 2026-12-03)

**Pointer (2026-12-04):** continued in `analysis/proof/NOTES.md` (irreducibility lemma, rank lemma, (A') β/γ splits, general-n weight lists).

Status tags: **[source]** read in a paper; **[proved]** proved here, with the argument given;
**[computed-mod-prime]** msolve, Gröbner basis modulo one large random prime (this is what msolve 0.11's
"characteristic 0" mode does for these systems, see Section 5); **[computed-modp]**
modulo a prime; **[numerical]** floating-point evidence; **[judgment]**.

## 1. Notation

- An explicit method has $s$ stages, $A$ strictly lower triangular, $c=A\mathbf 1$, $C=\operatorname{diag}(c)$,
  and weights $b$. Since $c_1=0$, every vector $w\,c$ below vanishes at stage 1, and $b_1$ occurs in no
  spine condition. $P$ denotes restriction of a vector to stages $2,\dots,s$.
- **Words.** $w$ is a word in the letters $A$ and $C$ with length $|w|$. The *exact image* $w\cdot t$
  is the polynomial obtained by applying the letters to the function $t$, with $A\mapsto J$,
  $(Jf)(t)=\int_0^t f$, and $C\mapsto$ multiplication by $t$. Adjoints on $[0,1]$:
  $\int_0^1\omega\,(Jf)=\int_0^1(J^*\omega)f$ with $(J^*\omega)(t)=\int_t^1\omega$.
- **Weighted spine systems.** For a polynomial weight $\omega(t)$,
  $$G(\omega;p,s):\qquad b^Tw\,c=\int_0^1\omega(t)\,(w\cdot t)(t)\,dt\quad\text{for all words } |w|\le p-2 .$$
  These are the spine-tree conditions of orders $2,\dots,p$ (the order-1 condition is omitted, as in
  `analysis/sp912`). $\mathrm{Sp}_n(p,s)=G\big((1-t)^n/n!;p,s\big)$ is Butcher's weighted spine
  system: for the tall tree, $b^TA^{m-2}c=\int(1-t)^n/n!\;t^{m-1}/(m-1)!=1/(n+m)!$, which is
  Butcher 1985 eq. (1.3). $\mathrm{Sp}(p,s)=\mathrm{Sp}_0(p,s)$.
- **D(1)$_n$:** $\sum_i b_ia_{ij}=b_j(1-c_j)/(n+1)$ for $j=2,\dots,s$. For $n=0$ this is the usual D(1)
  (restricted to stages $\ge2$).
- $\delta:=A^Tb-(I-C)b/(n+1)$ (so D(1)$_n$ is $P\delta=0$). Note $(A^Tb)_s=0$, so
  $\delta_s=-b_s(1-c_s)/(n+1)$.

## 2. Two elementary facts

**Lemma 0 (truncation).** [proved] If $u\in\mathbb C^s$ has $u_j=0$ for $j>r$ and
$u^Tw\,c=\int\omega'\,(w\cdot t)$ for all $|w|\le q-2$, then the leading $r\times r$ block of $A$ with
weights $u_1,\dots,u_r$ lies in $G(\omega';q,r)$.
*Proof.* For $i\le r$, $(w\,c)_i$ involves only $a_{kl}$ with $l<k\le i\le r$ (lower triangularity),
so it equals the same quantity computed from the leading block. $\square$

**Lemma 1 (left cuts; Butcher 1965 Lemmas 2–3 in this language).** [proved] If
$(b,A,c)\in G(\omega;p,s)$, then for $|w|\le p-3$:
$(A^Tb)^Tw\,c=\int(J^*\omega)(w\cdot t)$ and $((\gamma I-C)b)^Tw\,c=\int(\gamma-t)\omega\,(w\cdot t)$
for any constant $\gamma$. The first vector vanishes at stage $s$, and the second does when
$\gamma=c_s$. With $\omega=(1-t)^n/n!$: $J^*\omega=(1-t)^{n+1}/(n+1)!$, which gives Butcher's Lemma 2
($\mathrm{Sp}_n(p,s)\Rightarrow\mathrm{Sp}_{n+1}(p-1,s-1)$ on the leading block). If $c_s=1$,
$(1-t)\omega=(n+1)J^*\omega$ gives Lemma 3. *Proof.* $b^TAw\,c$ is the condition for the word $Aw$, and
$\int\omega\,J(w\cdot t)=\int(J^*\omega)(w\cdot t)$; similarly for $C$. $\square$

## 3. The left two-kill lemma

**Lemma 2.** [proved] Let $(b,A,c)\in\mathrm{Sp}_n(p,s)$ with $p\ge4$, $s\ge3$, over $\mathbb C$. For
$(x,y,z)\in\mathbb C^3$ put
$$u_{xyz}:=x\,b+y\,A^Tb+z\,Cb,\qquad \ell_{xyz}(t):=x+y\,\frac{1-t}{n+1}+z\,t,\qquad
\omega_{xyz}:=\frac{(1-t)^n}{n!}\,\ell_{xyz}.$$
Then at least one of the following holds. (The three cases are defined so that every point falls in
one of them; they can overlap, e.g. (i) and (ii-a) when D(1)$_n$ holds and also some other $u$ kills
stages $s-1,s$.)
1. **(i)** D(1)$_n$ holds. Then $b_s(1-c_s)=0$.
2. **(ii-a)** There are $(x,y,z)$ with $u_{s-1}=u_s=0$ (for $u=u_{xyz}$) and $\ell_{xyz}\not\equiv0$.
   Then the leading $s-2$ stages, with weights $u_1,\dots,u_{s-2}$, lie in
   $G\big((\alpha-t)(1-t)^n/n!;\,p-1,\,s-2\big)$ for some $\alpha\in\mathbb C$ (if $\ell_{xyz}$ has
   degree 1), or in $\mathrm{Sp}_n(p-1,s-2)$ (if $\ell_{xyz}$ is a nonzero constant; call this
   $\alpha=\infty$).
3. **(ii-b)** Neither: D(1)$_n$ fails, and the only $(x,y,z)$ (up to scale) with $u_{s-1}=u_s=0$ is
   $(-\tfrac1{n+1},1,\tfrac1{n+1})$, i.e. $u=\delta$. Then $\delta_{s-1}=0$ and $b_s(1-c_s)=0$.

*Proof.*
- **Fact A.** For $|w|\le p-3$, $u_{xyz}^Tw\,c=\int\omega_{xyz}(w\cdot t)$. This is Lemma 1 applied to
  each of the three terms: $x\,b^Tw\,c$ is the condition for $w$, $y\,b^TAw\,c$ the condition for
  $Aw$, $z\,b^TCw\,c$ the condition for $Cw$; all have length $\le p-2$. And
  $J^*\big((1-t)^n/n!\big)=(1-t)^{n+1}/(n+1)!=\frac{(1-t)^n}{n!}\cdot\frac{1-t}{n+1}$.
- **Fact B.** If $Pu_{xyz}=0$ then $\ell_{xyz}\equiv0$. Indeed, $w\,c$ vanishes at stage 1, so
  $u^Tw\,c=(Pu)^T(Pw\,c)=0$ for $|w|\le p-3$. Taking $w=C^j$ ($j=0,\dots,p-3$), whose image is
  $t^{j+1}$, Fact A gives $\int_0^1(1-t)^n\,t\,\ell(t)\,t^j\,dt=0$ for $j\le p-3$. Since $p-3\ge1$, the
  polynomial $\bar\ell$ (conjugated coefficients, degree $\le1$) is a combination of these $t^j$, so
  $\int_0^1(1-t)^nt\,|\ell(t)|^2dt=0$, hence $\ell\equiv0$. (This is the only place where anything
  beyond algebra is used. It concerns the fixed exact weight, not the unknown coefficients, so the
  lemma holds for complex methods.)
- $\ell_{xyz}\equiv0$ iff $x+\frac{y}{n+1}=0$ and $z-\frac{y}{n+1}=0$, i.e.
  $(x,y,z)\propto(-\frac1{n+1},1,\frac1{n+1})$, i.e. $u_{xyz}\propto\delta$.
- If $P\delta=0$, we are in (i). At $j=s$, D(1)$_n$ reads $0=b_s(1-c_s)/(n+1)$.
- If $P\delta\neq0$, Fact B shows that $(x,y,z)\mapsto Pu_{xyz}$ is injective (its kernel lies in the
  line of $\delta$, and $P\delta\ne0$). The two linear conditions $u_{s-1}=u_s=0$ on $\mathbb C^3$ have a
  solution space $K$ of dimension $\ge1$. If $K$ contains a vector not proportional to
  $(-\frac1{n+1},1,\frac1{n+1})$, take it: $\ell\not\equiv0$, case (ii-a). Write $\ell=\beta+\gamma t$.
  If $\gamma\ne0$, rescale $(x,y,z)$ by $-1/\gamma$ so that $\ell=\alpha-t$, $\alpha=-\beta/\gamma$. If
  $\gamma=0$, then $\beta\ne0$; rescale so that $\ell=1$. In both cases $Pu\neq0$, $u$ vanishes at
  stages $s-1,s$, and Fact A plus Lemma 0 (with $r=s-2$, $q=p-1$) give the stated block. Otherwise
  $K$ is the line of $\delta$: case (ii-b), and $\delta_{s-1}=\delta_s=0$, with
  $\delta_s=-b_s(1-c_s)/(n+1)$. $\square$

Assumptions used: $p\ge4$, $s\ge3$; nothing is assumed nonzero. The cases are exhaustive by
construction: (i) is "$P\delta=0$"; under "$P\delta\ne0$", (ii-a) and (ii-b) split on whether $K$
contains a vector off the line of $\delta$.

**Corollary 3 ($c_s=1$ criterion).** [proved] Let $(b,A,c)\in\mathrm{Sp}_n(p,s)$, $p\ge4$, with
$b_s\ne0$ and $c_s\ne1$. Then (i) and (ii-b) are impossible, so there is
$\alpha\in\mathbb C\cup\{\infty\}$ such that the leading $s-2$ stages lie in
$G_\alpha:=G\big((\alpha-t)(1-t)^n/n!;p-1,s-2\big)$ (with $G_\infty=\mathrm{Sp}_n(p-1,s-2)$).
Consequently: **if $G_\alpha=\emptyset$ for every $\alpha\in\mathbb C\cup\{\infty\}$, and
$\mathrm{Sp}_n(p,s-1)=\emptyset$ (which covers $b_s=0$, by Butcher's Lemma 4), then every point of
$\mathrm{Sp}_n(p,s)$ has $c_s=1$.**
Remarks:
- $\alpha=1$ gives $G_1=\mathrm{Sp}_{n+1}(p-1,s-2)\cdot(n+1)$ (same system up to scaling $u$), and
  $\alpha=\infty$ gives $\mathrm{Sp}_n(p-1,s-2)$.
- In terms of the method, (ii-a) with $u=A^Tb+\theta(c_sI-C)b$ (the combination used when $c_s\ne1$)
  gives $\alpha=(\frac1{n+1}+\theta c_s)/(\frac1{n+1}+\theta)$; $\alpha=1$ needs $\theta=0$, i.e.
  $b_sa_{s,s-1}=0$.

## 3b. The two-kill lemma for a general weight

**Lemma 4.** [proved] Let $\omega\ne0$ be a polynomial of degree $d$.
(a) $\omega$, $J^*\omega$ and $t\omega$ are linearly dependent iff $\omega\propto(1-t)^d$.
(b) Suppose $\omega\not\propto(1-t)^d$, $s\ge3$, and $(b,A,c)\in G(\omega;p,s)$. Then there is
$r\in\operatorname{span}\{\omega,J^*\omega,t\omega\}$, $r\ne0$ (so $\deg r\le d+1$), such that the leading
$s-2$ stages (with suitable weights $u_1,\dots,u_{s-2}$) lie in $G(r;p-1,s-2)$.

*Proof of (a).* If $x\omega+yJ^*\omega+zt\omega=0$, differentiate (using $(J^*\omega)'=-\omega$):
$(x+zt)\omega'=(y-z)\omega$. If $z\ne0$, $\omega=\kappa(x+zt)^{(y-z)/z}$; as $\omega$ is a polynomial
of degree $d$, $\omega\propto(t-\tau)^d$ with $\tau=-x/z$. Evaluating the relation at $t=1$, where
$J^*\omega(1)=0$, gives $(x+z)\omega(1)=0$, and both alternatives give $\tau=1$. If $z=0$ and $x\ne0$,
$\omega'=(y/x)\omega$ forces $y=0$ and then $x\omega=0$, impossible; if $z=x=0$ then $yJ^*\omega=0$
forces $y=0$. Conversely $(1-t)^d$, $J^*(1-t)^d=(1-t)^{d+1}/(d+1)$, $t(1-t)^d$ are dependent. $\square$

*Proof of (b).* For $u=xb+yA^Tb+zCb$, Fact A of Lemma 2 holds verbatim with weight
$r_{xyz}=x\omega+yJ^*\omega+zt\omega$. The two conditions $u_{s-1}=u_s=0$ have a nonzero solution
$(x,y,z)$; by (a), $r_{xyz}\ne0$; Lemma 0 gives the block. (No degree condition is needed: if $Pu$
happens to be $0$, the block with zero weights is still, formally, a point of $G(r;p-1,s-2)$, since then
$\int r\,(w\cdot t)=0$ for all the words; every emptiness computation used here includes that case.
Correction 2026-12-03 after the independent check: an earlier version assumed $d+1\le p-3$ and used
positivity to show $Pu\ne0$; that is true but not needed.) $\square$

**The weights $(1-t)^d$ are exactly the stopping points.** For them (Butcher's $S_n$) the
three left vectors can be dependent (that is D(1)$_n$), and Lemma 2 applies instead.

**Corollary 5 (iterated reduction).** [proved] Assume $s-2(k-1)\ge3$ (so that Lemma 4 applies at every
level). Let $\mathcal W_d$ = nonzero polynomials of degree
$\le d$. If $G(r;p-k,s-2k)=\emptyset$ for all $r\in\mathcal W_k$, and $G((1-t)^j;p-i,s-2i)=\emptyset$ for
all $1\le i<k$ and $0\le j\le i$, then
$G(r;p-1,s-2)=\emptyset$ for all $r\in\mathcal W_1$. (Induction: a point of $G(r_i;p-i,s-2i)$ with
$r_i\in\mathcal W_i$ either has $r_i\propto(1-t)^j$ (empty by hypothesis) or yields, by Lemma 4(b), a point
of $G(r_{i+1};p-i-1,s-2i-2)$ with $r_{i+1}\in\mathcal W_{i+1}$.)

## 4. What this gives for (9,12)

The pattern of Butcher's 1965 proof of $(7,8)$ is: Lemma 2 maps $\mathrm{Sp}_0(7,8)$ into
$\mathrm{Sp}_1(6,7)$, Lemma 12 forces $c_7=1$ there, a rank argument forces $c_8=1$, and Lemma 6
($c_{s-1}=c_s=1$) leads to a member of $S(6,6)=\emptyset$ [source: Butcher 1965, Lemma 13,
pp. 416; Lemma 6 p. 414]. The same pattern
for $(9,12)$:
1. $\mathrm{Sp}_0(9,12)\Rightarrow\mathrm{Sp}_1(8,11)$ on stages $1..11$ (Lemma 1).
2. **(A)** If $\mathrm{Sp}_1(8,11)$ forces $c_{11}=1$, then $c_{11}=1$.
3. **(B)** If $G(\alpha-t;8,10)=\emptyset$ for all $\alpha\in\mathbb C$, then Corollary 3 (with
   $\mathrm{Sp}_0(9,11)=\emptyset$ and $\mathrm{Sp}_0(8,10)=\emptyset$, both Butcher 1985) forces
   $c_{12}=1$.
4. $c_{11}=c_{12}=1$: Butcher's Lemma 6 gives a point of $\mathrm{Sp}_1(8,10)$, which is empty
   (Butcher 1985, whose proof uses only the conditions (1.3), for every integer $n\ge0$).

So **(A) and (B) together imply that no 12-stage method of order 9 exists.** Both are statements about
systems one size smaller than Sp(9,12). (A) is a "$c_s=1$ at the minimal stage count" lemma, the
analogue of Butcher's Lemma 12 ($S(6,7)\Rightarrow c_7=1$); (B) is an extension of Butcher 1985 from
the weights $(1-t)^n$ to $\alpha-t$.

**Reduction of (B) to one small computation.** [proved] By Corollary 3 (with $n=0$, $s=12$) and
Corollary 5 (with $k=3$): if $b_{12}\ne0$ and $c_{12}\ne1$, the leading 10 stages lie in $G(r_1;8,10)$
with $r_1\in\mathcal W_1$. The stops are $r_1\propto1$ and $r_1\propto1-t$, i.e. $\mathrm{Sp}_0(8,10)$ and
$\mathrm{Sp}_1(8,10)$ (empty, Butcher 1985). Otherwise Lemma 4 gives $G(r_2;7,8)$ with $r_2\in\mathcal W_2$,
with stops $\mathrm{Sp}_j(7,8)$, $j=0,1,2$ (empty, Butcher 1965, Lemma 13, which covers every $S_n$).
Otherwise Lemma 4 gives $G(r_3;6,6)$ with $r_3\in\mathcal W_3$ (Lemma 4 needs $s\ge3$: $10,8\ge3$). Finally $b_{12}=0$ gives $\mathrm{Sp}_0(9,11)$,
which is empty by Lemma 1 and $\mathrm{Sp}_1(8,10)=\emptyset$. So
**(B) follows from: $G(r;6,6)=\emptyset$ for every nonzero cubic $r$.** That is four charts of at most
23 unknowns (Section 5).

**(A) is the remaining piece.** Note that (A) and (B) suffice by themselves. No D(1) case split is
needed: (A) gives $c_{11}=1$ from $b^TA$, and (B) gives $c_{12}=1$ in every case.

**Plan for (A), tested one level down.** The analogue of (A) one order lower is (A'):
$\mathrm{Sp}_1(7,9)\Rightarrow c_9=1$, and (A') + (B') give $\mathrm{Sp}_0(8,10)=\emptyset$ by the same
argument. Here (B') means $c_{10}=1$ on $\mathrm{Sp}_0(8,10)$, which follows from $G(\mathcal W_2;6,6)=\emptyset$
(computed). Lemma 2 with $n=1$, $s=9$, $c_9\ne1$, $b_9\ne0$ gives $u=xb+yA^Tb+zCb$ with
$u_8=u_9=0$ and $\ell_{xyz}\in\mathcal W_1$. There are three sub-branches.
- **$\ell\propto1$ ($\alpha=\infty$).** Then $z=y/2$, and $y\ne0$ (otherwise $b_8=b_9=0$). Normalize
  $y=2$, $z=1$; $u_9=(x+c_9)b_9=0$ gives $x=-c_9$; $u_8=0$ is
  **$E_\beta:\ (c_8-c_9)b_8+2b_9a_{98}=0$**. The leading 7 stages with weights $u$ are in
  $\mathrm{Sp}_1(6,7)$, so $c_7=1$ (computed lemma: $\mathrm{Sp}_1(6,7)\Rightarrow c_7=1$, unless $u_7=0$,
  which gives $\mathrm{Sp}_1(6,6)=\emptyset$).
- **$\ell\propto1-t$ ($\alpha=1$).** Then $x+z=0$; $u_9=x(1-c_9)b_9=0$ gives $x=0$, so $u\propto A^Tb$,
  and $u_8=0$ is **$E_\gamma:\ a_{98}=0$**. The leading 7 stages are in $\mathrm{Sp}_2(6,7)$, so $c_7=1$
  (needs $\mathrm{Sp}_2(6,7)\Rightarrow c_7=1$, i.e. $G((\alpha-t)(1-t)^2;5,5)=\emptyset$: computed,
  `ms/ga2_5_5.ms`).
- **Generic $\ell$** ($\ell=\alpha-t$, $\alpha\ne1$ finite). The leading 7 stages lie in
  $G((1-t)(\alpha-t);6,7)$. *Correction (same day):* I first planned to push this one level further
  to $G(r;5,5)$ with $r\in(1-t)\mathcal W_2$, but that system is **not** empty [numerical: LM finds
  exact solutions, e.g. $r=(1-t)(t^2-\tfrac87t+\tfrac27)$ and $r=(1-t)(t^2-t+\tfrac17)$]. Instead,
  close this branch directly: $G((1-t)(\alpha-t);6,7)$ with $\alpha\ne1$ (system `ms/gfa_6_7.ms`).
  [numerical: LM on $G((1-t)(\alpha-t);6,7)$ with $\alpha$ free finds solutions only at $\alpha=1$,
  4/120.]

So (A') reduces to three systems: $\mathrm{Sp}_1(7,9)$ + $c_7=1$ + $E_\beta$ (resp. $E_\gamma$), with
$c_9\ne1$ and $b_9\ne0$ (46 unknowns; `ms/A79_beta.ms`, `ms/A79_gamma.ms`), and
$G((1-t)(\alpha-t);6,7)$ with $\alpha\ne1$ (30 unknowns; `ms/gfa_6_7.ms`). In general, for weight $n$, $E_\beta$ reads
$(c_{s-1}-c_s)b_{s-1}+(n+1)b_sa_{s,s-1}=0$.

For (A) itself ($s=11$, $n=1$) the same split gives $E_\beta$ and $E_\gamma$ (with $s=11$) plus $c_9=1$
(from (A') for $n=1$ and $n=2$: the leading 9-stage block is in $\mathrm{Sp}_1(7,9)$ resp.
$\mathrm{Sp}_2(7,9)$), 67 unknowns (`ms/A811_beta.ms`, `ms/A811_gamma.ms`), and the generic branch
$G((1-t)(\alpha-t);7,9)$, $\alpha\ne1$ (about 46 unknowns).

Status of the computations: Section 5.

### 4b. Results of Butcher's that the argument uses, and why they hold for spine systems

Butcher's sets $S_n(p,s)$ are defined by *all* order conditions with weight $n$ (1965, p. 410). The
argument here applies his results to $\mathrm{Sp}_n(p,s)\supseteq S_n(p,s)$, so it needs each proof to use
only spine conditions. In what follows, "spine" means the following. Every quantity paired in the
proof is a left vector $b^T u$ ($u$ a word in $A,C$) times a right vector $v\,c$ ($v$ a word); the
pairing $b^Tu\,v\,c$ is then a spine condition. A right vector such as $c'_i c'_i$ (two $A$-chains
multiplied together) would *not* be spine.

| result | where | used for | spine only? |
|---|---|---|---|
| Lemma 2 (drop last stage, $b\to b^TA$, $n\to n+1$) | 1965 p. 411 | Lemma 1 here | reproved here (Lemma 1), spine-only by construction |
| Lemma 3 ($c_s=1$: $b\to b(1-c)/(n+1)$) | 1965 p. 412 | Lemma 1 here | reproved here (Lemma 1) |
| Lemma 4 ($b_s=0$: drop stage $s$) | 1965 p. 413 | $b_s=0$ branches | trivial: stage $s$ then occurs in no condition |
| Lemma 6 ($c_{s-1}=c_s=1\Rightarrow S(p-1,s-2)$) | 1965 p. 414 | final step | Lemma 3 then Lemma 4; reproved by Lemma 1 |
| Lemma 13 ($S_n(7,8)=\emptyset$, every $n$) | 1965 p. 416 | stops $\mathrm{Sp}_j(7,8)$, $j=0,1,2$ | yes, checked by reading: every $U$ entry used in Lemmas 9–13 is a word applied to $c$ ($c$, $c^2$, $c^3$, $2c'-c^2$, $(2c'-c^2)(c-c_2)$, $3c''-c'c$, $c''c$, $c'c^2$, $4c'''-c''c$, $c'c$, …), and every $V$ entry is a left word of $b$ ($b$, $bc$, $bc^2$, $(n+1)b'-(1-c)b$, its products with $(c-c_7)$ or $(1-c)$, $(n+2)b''-b'(1-c)$, $(n+3)\sum_jb_j(1-c_j)a_{ji}-b_i(1-c_i)^2$), pp. 414–416. Lemma 13 also uses Lemma 5 ($c_2=0$: merge stages 1, 2), whose proof shows that *every* elementary weight is unchanged, so spine ones in particular. The earlier assessment (`analysis/CASE_ANALYSIS_ASSESSMENT.md`) reached the same conclusion. |
| Theorem ($S_n(8,10)=\emptyset$, every integer $n\ge0$) | 1985 p. 521 (Theorem), p. 522 eq. (1.3) | stops $\mathrm{Sp}_0(8,10)$, $\mathrm{Sp}_1(8,10)$, and the last step of the (9,12) argument | yes, [source]: p. 522 says the proof uses only the conditions (1.3), $b^TZ_{m-1}\cdots Z_2c=z_2\cdots z_{m-1}/(n+m)!$, $Z_i\in\{A,C\}$, which are exactly $\mathrm{Sp}_n(8,10)$ in the normalization of Section 1 |

The stops $\mathrm{Sp}_j(7,8)$ for $j=0$ also follow from the computations here (Section 5: Lemma 1,
Corollary 3 at (6,7) with $n=1$, Corollary 3 at (7,8) with $n=0$, then Lemma 6). For $j=1,2$ they would
follow in the same way from the charts $(1-t)\mathcal W_2$ and $(1-t)\mathcal W_3$ on $(5,5)$ and $\mathcal W_3$ on
$(6,6)$, once those finish. The 1985 theorem is not replaced by anything here, except that
$\mathrm{Sp}_0(8,10)=\emptyset$ would follow from (A') (Section 4) if the two (A') systems are empty.

## 5. Computations

Generators: `genalpha.py` (weight $\alpha W_1-W_2$ with an unknown $\alpha$), `genweight.py` (weight
coefficients may be unknowns; extra equations; saturations $T\,e-1$). Both write msolve input in
the reduced variables of `analysis/sp912/genms.py`, and `genweight.py` reproduces `genalpha.py`'s
equations term by term. msolve 0.11 on the workstation, one thread, `-g 2`. "Empty" means the reduced
Gröbner basis is $[1]$. Files: `ms/*.ms`; logs on the workstation in `~/rk_lowerbound/ms/`.

Status of "char 0" (corrected after the independent check): for these runs msolve 0.11 in
characteristic-0 mode (`-g 2`) returns $[1]$ after computing the Gröbner basis modulo **one** random
prime of about $2^{30}$, without a rational check (`lifting-gb.c`; the verbose log shows one "Initial
prime"). So every "empty" below means **empty modulo one random large prime**: strong evidence, not a
proof. Each load-bearing case needs a certificate over $\mathbb Q$ (FUTURE_TASKS item 11), or a check
with an independent exact system (Singular or Macaulay2 over $\mathbb Q$).

| system | meaning | eqs / unknowns | result | time, memory |
|---|---|---|---|---|
| $G(\alpha-t;5,5)$ | $\mathrm{Sp}_0(6,7)$, $c_7\ne1$ | 15 / 15 | empty mod one random prime | <1 s |
| $G((\alpha-t)(1-t);5,5)$ | $\mathrm{Sp}_1(6,7)$, $c_7\ne1$ | 15 / 15 | empty mod one random prime | <1 s |
| $G(\alpha-t;6,6)$ | $\mathrm{Sp}_0(7,8)$, $c_8\ne1$ | 31 / 21 | empty mod one random prime | 3.5 s, 94 MB |
| $G((\alpha-t)(1-t);6,6)$ | $\mathrm{Sp}_1(7,8)$, $c_8\ne1$ | 31 / 21 | empty mod one random prime | 3.3 s, 94 MB |
| $G(r;6,6)$, $r\in\mathcal W_2$ (charts $1$; $q_0+t$; $q_0+q_1t+t^2$) | | 31 / 20–22 | empty mod one random prime | ≤ 8 s, 190 MB |
| $G(r;5,5)$, $r\in(1-t)\mathcal W_1$ (charts $1-t$; $(1-t)(q_0+t)$) | | 15–16 / 14–16 | empty mod one random prime | <1 s |
| $G(r;5,5)$, $r\in\mathcal W_1$ | | 15 / 14–15 | empty mod one random prime | <1 s |

| $G((\alpha-t)(1-t)^2;5,5)$ (`ga2_5_5`) | $\mathrm{Sp}_2(6,7)$, $c_7\ne1$ | 17 / 17 | empty mod one random prime | <1 s |
| $G((\alpha-t)(1-t)^3;5,5)$ (`ga3w_5_5`) | $\mathrm{Sp}_3(6,7)$, $c_7\ne1$ | 18 / 18 | empty mod one random prime | <1 s |
| $\mathrm{Sp}_3(6,6)$ (`sp3_6_6`) | | 31 / 20 | empty mod one random prime | <1 s |
| $G(r;5,4)$, $r\in\mathcal W_3$ (`gw4_5_4_c0..c3`) | | 15 / 9–12 | empty mod one random prime | <1 s |
| $G(r;5,4)$, $r$ monic quartic (`gw4_5_4_c4`) | | 15 / 13 | **not empty** (347-element basis) | 1 s |
| control: $\mathrm{Sp}(6,7)$, $c_7\ne1$, $b_7\ne0$ directly (`ctl_67_c7ne1`) | Butcher Lemma 12, $n=0$ | 33 / 29 | empty (mod 65521) | seconds |

Consequences [computed-mod-prime, plus Lemmas 1–4 and Corollary 3]:
- $\mathrm{Sp}_n(6,7)\Rightarrow c_7=1$ for $n=0,1,2,3$. This is Butcher's Lemma 12 for these $n$, by a
  different route. The inputs are $G((\alpha-t)(1-t)^n;5,5)=\emptyset$ (`ga_5_5`, `ga1_5_5`, `ga2_5_5`,
  `ga3w_5_5`), $\mathrm{Sp}_n(5,5)=\emptyset$ (these are the values $\alpha=1$ of the same systems:
  $(1-t)^{n}=(1-t)^{n-1}(1-t)$, plus `gw4_5_5_c0` for $n=0$) and $\mathrm{Sp}_n(6,6)=\emptyset$
  (`gw3_6_6_c0..c2` contain $(1-t)^j$, $j\le2$; `sp3_6_6`).
- $\mathrm{Sp}_0(7,8)=\emptyset$: Lemma 1 gives $\mathrm{Sp}_1(6,7)$, hence $c_7=1$. Corollary 3 at $(7,8)$
  with $G(\alpha-t;6,6)=\emptyset$ and $\mathrm{Sp}_0(6,6)=\emptyset$ gives $c_8=1$ (with $b_8=0$ excluded by
  $\mathrm{Sp}_0(7,7)\to\mathrm{Sp}_1(6,6)=\emptyset$). Lemma 6 then gives $\mathrm{Sp}_1(6,6)=\emptyset$.
- On $\mathrm{Sp}_0(8,10)$: $c_{10}=1$ (Corollary 5 with $k=2$).

**Numerical checks and warnings.**
- [numerical] $G(r;5,5)$ with $r\in(1-t)\mathcal W_2$ is *not* empty. LM finds exact solutions
  (residual $10^{-16}$, coefficients $\le2.3$), e.g. at $r\propto(1-t)(t^2-\tfrac87t+\tfrac27)$ and
  $(1-t)(t^2-t+\tfrac17)$. So the chain of Corollary 5 cannot be pushed one level further in the
  (A') generic branch; I close that branch directly instead (`gfa_6_7`).
- [numerical] $G(\text{monic cubic};6,6)$: 0 of 150 LM starts. The best residuals ($2\times10^{-11}$) drift
  to infinity under Gauss–Newton polishing, with coefficients $10^2$–$10^5$ and $q$ tending to about
  $(-0.238,1.250,-2.000)$. This is the usual pattern of an empty system (FINDINGS item 9), but it is
  no proof; the char-0 run of chart c3 is still going.
- [numerical] $G((1-t)(\alpha-t);6,7)$ with $\alpha$ free: 4/120 solutions, all at $\alpha=1$.
  $G((1-t)(\alpha-t);7,9)$: 0/300 (best $1.6\times10^{-7}$ near $\alpha=1$); the positive control
  ($\alpha=1$ allowed, $\mathrm{Sp}_2(7,9)$ has solutions) did not succeed here either, so that run says
  little.

**Input-format bug, found and fixed.** msolve 0.11 misreads parentheses in its input
(`x*(y-1)-1, (x+1)*(x-2)` returned $[1]$, while the expanded system has solutions). `genweight.py`
now expands every extra or saturation expression with sympy and asserts that no parenthesis is
written. Every result in the table above came from a parenthesis-free file. The first runs of
the (A') sub-branch systems used parentheses; they were stopped, and their results (none had
finished) are discarded.

## 6. The right side, and Butcher's 1985 cases

**Right two-kill.** [proved] For a real method with $c_2\ne0$ and $p\ge4$: the vectors $Pc$, $PAc$,
$Pc^2$ are linearly independent. (A relation $xc+yAc+zc^2=0$ on stages $2..s$ has exact image
$h=xt+(y/2+z)t^2$ orthogonal to all left weights $t^j$, $j\le p-3$, through $b^TC^j$; with $h=t\tilde h$,
$\deg\tilde h\le1\le p-3$, positivity gives $h=0$, so $x=0$, $y=-2z$, and stage 2 gives $zc_2^2=0$.) So
there is $v=xc+yAc+zc^2\ne0$ with $v_2=v_3=0$ and exact image $h\ne0$; the trailing stages
$4..s$, with $b$ and "innermost vector" $v$, satisfy $b^Tw\,v=\int\omega\,(w\cdot h)$ for
$|w|\le p-3$ (a generalized scheme in the sense of Butcher 1975, with right function $h$).
- $h\propto t^2$ iff $x=0$, iff (using $v_2=zc_2^2=0$) $v=yAc$ with $a_{32}c_2=0$: **Butcher 1985 case b**.
- $h\propto t$ iff $y=-2z$, $x=-zc_2$, iff $c_3(c_3-c_2)=2a_{32}c_2$: **Butcher 1985 case c**.
- otherwise: **case a** (Butcher's $D$ with $R,S\ne0$).
[source for cases a–c: Butcher 1985 p. 523; correspondence checked here.] So Butcher's case splits
for $D$ are exactly the "stops" of the right-hand two-kill ($h\propto t^j$, the right-hand analogue
of $\omega\propto(1-t)^j$). His left vector $B$ ($B_8=B_9=B_{10}=0$, cost 2, cases A–F) is the
left-hand analogue at cost 2; I have not matched cases A–F one by one.

**Reflection.** [proved, routine] Reversing the stage order and transposing
($A\mapsto RA^TR$, nodes $c\mapsto 1-Rc$, $b\leftrightarrow d$ reversed, $t\mapsto1-t$; $R$ the
reversal permutation) maps the conditions $b^Tw\,d=\int\omega\,(w\cdot g)$, $|w|\le N$, to the same
kind of conditions with $(\omega,g)$ replaced by $(g(1-t),\omega(1-t))$: the adjoint $J^*$ becomes $J$
under $t\mapsto1-t$, and multiplication by $t$ becomes multiplication by $1-t$, so the set of conditions
with $|w|\le N$ is mapped onto the span of the new ones. Left weights $(1-t)^n$ correspond to right functions
$t^n$; this is Butcher's (1975) two-parameter family of generalized schemes. The right two-kill is the
left two-kill of the reflected scheme.

**Interpretation.** [judgment] The two-kill lemmas show that every case of a Butcher-style
analysis in which some combination weight is *not* a power of $(1-t)$ (left) or of $t$ (right) can be
pushed down to small systems, which msolve settles in seconds. What is left are the branches in which
all the weights are Butcher's $(1-t)^n$, $t^m$; these are the branches where $c_s=1$, D(1) and
similar structure live.

## 7. What the (9,12) argument depends on (for re-running and certification)

The input files are in `analysis/lower_bound/ms/` (copies on the workstation in
`~/rk_lowerbound/ms/`, with `.out` and `.log`). Run with `msolve -f X.ms -o X.out -g 2 -t 1`; files
with first-line characteristic 0 were run in characteristic 0. Each item below must become a
certificate over $\mathbb Q$ (FUTURE_TASKS item 11) before the argument is a proof.

**Part (B): $c_{12}=1$ on $\mathrm{Sp}(9,12)$.** Proved modulo:
1. `gw3_6_6_c0.ms`, `gw3_6_6_c1.ms`, `gw3_6_6_c2.ms`, `gw3_6_6_c3.ms`: $G(r;6,6)=\emptyset$ for all
   nonzero cubics $r$ (charts: $r=1$; $q_0+t$; $q_0+q_1t+t^2$; $q_0+q_1t+q_2t^2+t^3$). **c0–c2: empty
   modulo one random prime. c3: open.** My run segfaulted after 26 min at 15.8 GB (exit 139; with
   `ulimit -v` 16 GB; the checker reports a hash-table crash in msolve). The independent checker is
   rerunning it mod $p$; I stopped my duplicate run.
2. Butcher 1985 ($\mathrm{Sp}_0(8,10)=\mathrm{Sp}_1(8,10)=\emptyset$) and Butcher 1965 Lemma 13
   ($\mathrm{Sp}_j(7,8)=\emptyset$, $j\le2$); see Section 4b.
3. Lemmas 1, 2, 4 and Corollaries 3, 5 (Sections 2–3b), which are pen-and-paper and should be
   checked independently.

**Part (A): $c_{11}=1$ on $\mathrm{Sp}_1(8,11)$.** Not yet reduced to finished computations.

**Final step:** Lemma 6 (via Lemma 1) and $\mathrm{Sp}_1(8,10)=\emptyset$ (Butcher 1985).

Logs: `logs/` has the numerical runs (`cs_*.log`: $c_s$ fixed or free, columns
`p s n cs k ok maxres maxcoef c_s c_2 nfev time`; `gs_*.log`: weight $\alpha-t$ with $\alpha$ free;
`gws_79_1mt.log`), and `logs/ms/` has the msolve outputs of finished runs and the run summaries
(exit code 139 = msolve segfault).

**Calibration results (not needed for (9,12), but they test the method):**
- `ga_5_5`, `ga1_5_5`, `ga2_5_5`, `ga3w_5_5`, `gw4_5_5_c0`, `gw3_6_6_c0..c2`, `sp3_6_6`: these give
  $\mathrm{Sp}_n(6,7)\Rightarrow c_7=1$ for $n\le3$.
- `ga_6_6`, `ga1_6_6`: these give $\mathrm{Sp}_0(7,8)=\emptyset$ (with the above).
- `ctl_67_c7ne1` (mod $p$): direct check of Lemma 12 for $n=0$.

## 8. A recursive scheme for the "$c_s=1$" lemmas

Write $\mathrm{F}(n,p,s)$ for the statement "every point of $\mathrm{Sp}_n(p,s)$ has $c_s=1$". Lemma 2
gives a recursive proof scheme. [proved, as a reduction] $\mathrm{F}(n,p,s)$ holds if:
1. $\mathrm{Sp}_n(p,s-1)=\emptyset$ (this covers $b_s=0$);
2. **generic branch:** $G((1-t)^n(\alpha-t);p-1,s-2)$ with $\alpha\ne1$ is empty;
3. **$\beta$ branch ($\ell\propto1$):** $\mathrm{Sp}_n(p,s)$ + $E_\beta$ +
   $\{c_{s-2}=1\}$ is empty when $c_s\ne1$ and $b_s\ne0$. Here
   $E_\beta=(c_{s-1}-c_s)b_{s-1}+(n+1)b_sa_{s,s-1}$. The block $u=-c_sb+(n+1)A^Tb+Cb$ on stages
   $1..s-2$ lies in $\mathrm{Sp}_n(p-1,s-2)$, so $c_{s-2}=1$ may be added if $\mathrm{F}(n,p-1,s-2)$ holds and
   $\mathrm{Sp}_n(p-1,s-3)=\emptyset$ (the case $u_{s-2}=0$);
4. **$\gamma$ branch ($\ell\propto1-t$):** $\mathrm{Sp}_n(p,s)$ + $\{a_{s,s-1}=0\}$ + $\{c_{s-2}=1\}$ is empty
   when $c_s\ne1$ and $b_s\ne0$. The block is $u=A^Tb\in\mathrm{Sp}_{n+1}(p-1,s-2)$, so $c_{s-2}=1$ needs
   $\mathrm{F}(n+1,p-1,s-2)$ and $\mathrm{Sp}_{n+1}(p-1,s-3)=\emptyset$.

Instances:
- $\mathrm{F}(n,6,7)$, $n\le3$: items 3 and 4 are not needed, because $G((1-t)^n(\alpha-t);5,5)$ is empty
  for *all* $\alpha$, including $\alpha=1$, and $\mathrm{Sp}_n(5,5)=\emptyset$ (the case $\alpha=\infty$).
  **Done** [computed-mod-prime].
- (A') $=\mathrm{F}(1,7,9)$: needs $\mathrm{F}(1,6,7)$ and $\mathrm{F}(2,6,7)$ (done), item 2 (`gfa_6_7`), item 3
  (`A79_beta`), item 4 (`A79_gamma`). **Running.** The variants `A79_*_D1` add D(1)$_{n}$ for the
  block $u$. That is valid in the block's Lemma 2 case (i); its case (ii-a) is empty by the $(5,5)$
  computations, and its case (ii-b) (pure defect) would still need its own system.
- (A) $=\mathrm{F}(1,8,11)$: needs (A'), $\mathrm{F}(2,7,9)$ (same scheme at $n=2$), item 2 ($G((1-t)(\alpha-t);7,9)$,
  $\alpha\ne1$, `gfa_7_9`, 47 unknowns), items 3–4 at $(8,11)$ (67 unknowns). These are 20 or more
  unknowns larger than (A'); whether msolve can do them directly is untested. If not, the blocks give
  more structure that can be added (D(1) of the block weights, as in `A79_*_D1`, and the right-side
  cases a/b/c of Section 6).

## 9. Status at the end of this session (2026-12-03, about 10:30)

**Proved by hand** (Sections 2–3b, 6; checked by an independent agent, with the wording fixes
applied): Lemma 0, Lemma 1 (Butcher's Lemmas 2, 3, 6 for spine systems), the left two-kill Lemma 2,
Corollary 3 (the $c_s=1$ criterion), Lemma 4 (two-kill for a general weight, and the characterization of the
stopping weights $(1-t)^d$), Corollary 5 (iterated reduction), the right two-kill and its
correspondence with Butcher's 1985 cases a/b/c, and the reflection symmetry.

**Reduction** (Section 4): $\mathrm{Sp}(9,12)=\emptyset$ follows from (A) $\mathrm{F}(1,8,11)$ and (B)
$\mathrm{F}(0,9,12)$, plus Butcher 1985. (B) follows from $G(\mathcal W_3;6,6)=\emptyset$ plus Butcher 1965/1985.

**Computed modulo one random prime** (msolve): every system in the Section 5 table. In particular:
$\mathrm{F}(n,6,7)$ for $n\le3$ (Butcher's Lemma 12); $\mathrm{Sp}_0(7,8)=\emptyset$ by the new route;
$c_{10}=1$ on $\mathrm{Sp}_0(8,10)$; three of the four charts for (B).

**Numerical:** $c_s=1$ at the minimal stage count for $(6,7)$, $(7,9)$, $(8,11)$ with $n\le2$ (not
at $(5,6)$). The cubic chart for (B) is consistent with emptiness (near-misses drift to infinity).
$G((1-t)(\alpha-t);6,7)$ has solutions only at $\alpha=1$.

**Computational limit reached.** msolve 0.11 segfaults (exit 139, at 14–23 GB, below the
`ulimit -v` caps of 16–30 GB) on every system of 30 or more unknowns tried here: `gfa_6_7` (char 0),
`A79_direct`, `A79_beta_D1`. `A79_gamma_D1` also segfaulted (26 GB). I stopped `A79_beta` and
`A79_gamma` (larger than the D1 variants). `gfa_6_7_p` (mod 65521, CPU 3, cap 31 GB, timeout 3 h)
was left running: result in `~/rk_lowerbound/ms/gfa_6_7_p.out`, summary line in `runms_summaryC.txt`.
So the (A') branch systems (46 unknowns) and `gfa_6_7` (30 unknowns) are not settled. The previous
agent's Sp(7,8) and Sp(8,10) runs probably hit the same wall.

**Recommended next steps.**
1. Certify the small computations over $\mathbb Q$: Singular or Macaulay2 (e.g. via Oscar.jl, installed under
   `~`), or a Nullstellensatz certificate, starting with the ones (B) and the $\mathrm{Sp}_0(7,8)$ calibration
   use (Section 7).
2. Finish chart c3 of (B) (the checker is running it); if msolve keeps crashing, split the chart
   (e.g. by $b_6=0$ vs. $b_6
e0$, or by the right-side cases a/b/c of Section 6) or use another engine.
3. For (A') and (A), make the branch systems smaller before calling a Gröbner engine. Inside each
   branch, apply the two-kill lemmas to the blocks again (D(1) of the block weights, the right-side
   cases a/b/c, and the generic right cases closed by small systems). This needs a generator for
   generalized schemes with a free innermost vector $d$ and right functions $h(t)$; the right-hand
   generic cases then become small systems in the same way as the left-hand ones.
   [judgment] With the generic cases closed this way, the remaining branches are those in which every
   weight is Butcher's $(1-t)^n$ or $t^m$; their number is what decides feasibility.
4. Formalize Lemmas 2 and 4 in Lean on the workstation (the coordinator agreed this can come later).

## 10. Second session (resumed 2026-12-03, about 10:45): making the (A') branches small

**Generalized schemes and their generator.** `gengen.py` writes msolve input for
$\mathcal G(\omega,h;N,k)$: $k$ stages $1..k$, $A$ strictly lower triangular, free nodes $C$, weights $b$,
innermost vector $d$, and conditions $b^Tw\,d=\int_0^1\omega\,(w\cdot h)$ for $|w|\le N$, where
$\omega$ and $h$ are polynomials (coefficients may be unknowns). Options:
- `rk=1` sets $d=c$. Then $\mathcal G(\omega,t;p-2,s-1)$ is $G(\omega;p,s)$ with stages renamed
  $i\mapsto i-1$; checked: the equations of `gengen.py 4 6 ... rk=1` and `genweight.py 6 7 ...` coincide
  term by term.
- `gauge=d|b|sub` fixes the diagonal scaling ($A\to SAS^{-1}$, $b\to S^{-1}b$, $d\to Sd$) on the open set
  where the fixed entries are nonzero.
- `satlast` writes a polynomial last, for msolve's `-S` (f4sat saturation, 32-bit primes only).
All expressions are expanded before writing.

**Right two-kill, general form.** [proved; it is Lemma 4 reflected] If $h\not\propto t^{\deg h}$, then
$h$, $Jh$, $th$ are linearly independent. (Differentiate $xh+yJh+zth=0$ to get
$(x+zt)h'=-(y+z)h$, so $h\propto(t-\tau)^m$; evaluating the relation at $t=0$, where $Jh(0)=0$, gives
$\tau=0$.) Then any $(x,y,z)\ne0$ with $v_1=v_2=0$, where $v=xd+yAd+zCd$, gives a point of
$\mathcal G(\omega,h';N-1,k-2)$ on stages $3..k$ with $d'=v$ and $h'=xh+yJh+zth\ne0$. For the RK case
$h=t$ (a stopping function), Section 6 gives the same conclusion as long as $c_2\ne0$, with stops
$h'\propto t$ (Butcher's case c) and $h'\propto t^2$ (case b).

**Memory caps.** The earlier segfaults (exit 139) happened close to the `ulimit -v` caps, which limit
*virtual* memory. For example, `gfa_6_7_p` has virtual size 23.4 GB at 19.9 GB resident. They are most
likely failed allocations, not a msolve bug as such. From now on, jobs run under
`systemd-run --user --scope -p MemoryMax=32G -p MemorySwapMax=0`, which caps resident memory at the
32 GB allowed for algebra jobs (`ms/runS.sh` on the workstation).

**f4sat.** The saturations $c_9\ne1$, $b_9\ne0$, $\alpha\ne1$ were previously encoded with an extra variable
$T$ ($T\,e-1$). msolve's `-S` option computes the saturation directly (F4-based) and avoids the extra
variable. Inputs: `ms/gfa_6_7_S.ms`, `ms/A79_beta_S.ms`, `ms/A79_gamma_S.ms` (prime 1073741827).
