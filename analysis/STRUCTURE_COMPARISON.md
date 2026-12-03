# Do the known 13-stage order-9 methods have Stepanov's structure?

Compared here: Stepanov's 15-stage order-10 method, eq. (5.10) of ETNA 63 (2025) 609–626;
Moenius's 13-stage order-9 method, at the embedding printed in his paper; and Khashin's 13-stage
order-9 method, after Newton refinement. Script: `stepanov_structure.py`. Full outputs are in
`*_structure.txt`.

## Stepanov's terms (Sections 2 and 4 of the paper)

- **Q- and D-vectors.** $Q(t)=A\Phi(t)-c^{|t|}/t!$ and $D(t)=(b.\Phi(t)^T)A-b.(1-c^{|t|})^T/t!$.
  Here $x.y$ is the elementwise product, $c^n$ is the elementwise power, and $t!$ is the tree
  factorial. The order conditions split into the quadrature conditions $bc^n=1/(n+1)$ plus either
  the Q-type conditions $b\,(Q(t_1).\cdots.Q(t_k).c^n)=0$ or the D-type conditions
  $D(t)\Phi(t')=0$.
- **Stage order** of stage $i$ (Def. 4.2): the largest $q$ with $Q_i(t)=0$ for all $|t|\le q$.
  **Strong stage order** (Def. 4.1) also requires every stage that stage $i$ uses to have strong
  stage order at least $q-1$.
- **SOL heuristic ("stage order layers").** Give the weighted stages stage order
  $q\ge p/2-1$. Then only the Q-type conditions with $k=1$ remain. Consecutive layers of stages
  with equal stage order make many more conditions redundant.
- **Node cluster** $(S,Q,D)$ (Def. 4.6): a set $S$ of stages with equal nodes, together with
  subspaces $Q\perp D$, $Q\perp b|_S$, $D\perp\mathbf 1|_S$. Its **cluster order** $p$ means
  $Q(t)|_S\in Q$ for $|t|\le p$. Its **co-order** $p^*$ means $D_{p^*}|_S\subseteq D$, where
  $D_p$ is the row-vector space of Sec. 4.
- **CNC heuristic ("counterpoised node clusters").** Split the stages into clusters, and make
  both the cluster order and the co-order high.
- **Notation in the tables below.** "o/o*" means order/co-order; "(d, d*)" means
  $(\dim Q,\dim D)$.

## Validation of the script

For Stepanov's method, the script reproduces the labels in his Fig. 6.1:
- Stage 1: $\infty$/4.
- Stages 2–6: 1/7, 2/6, 3/4, 3/4, 3/4.
- The clusters {7,13}, {8,14}, {9,10}, {11,12}: 4/4 with $(d,d^*)=(0,1)$.

There is one difference. For stage 15 the script reports stage order 5, while the figure shows 4.
Its strong stage order is 4, which is probably what the figure shows.

For Moenius's method, the script also reproduces his own stated properties:
- C(3) holds at weighted stages 5–8 and 10–13, and C(4) fails there.
- C(2) holds at stages 3, 4 and 9, and C(3) fails.
- D(1) holds in every column; column 3 satisfies D(4).
- $c_4=c_9=c_{10}$.

## Comparison

| feature | Stepanov (15, 10) | Moenius (13, 9) | Khashin (13, 9) |
|---|---|---|---|
| zero weights | stages 2–8 | stages 2, 3, 4, 9 | stage 2 only ($b_3\approx 6.7\times10^{-5}$) |
| distinct weighted nodes | 6 (Lobatto) | 9 | 11 |
| exactness of the weight rule | degree 9 = $2\cdot6-3$ (optimal with both ends) | degree 8 (interpolatory) | degree 8 |
| D(1), $c_s=1$ | yes, yes | yes, yes | yes, yes |
| opening stage orders | 1, 2, 3, 3, 3 (stages 2–6) | 1, 2, 2 (stages 2–4) | 1 (stage 2) |
| stage order of weighted stages | 4 (5 at stages 13–15) | 3 (stage 9, unweighted: 2) | 2 (stage 13: 3) |
| meets $q\ge p/2-1$ | yes ($4\ge4$) | no ($3<3.5$) | no |
| column 2 of $A$ below row 3 | all zero | nonzero only in rows 4 and 9 ($a_{9,2}=a_{4,2}$) | nonzero except $a_{13,2}$ |
| multi-stage node clusters | 4 pairs, all 4/4, type (0,1) | {4,9,10}: 3/1, type (2,0) | {9,10}: 2/1, type (1,0) |
| co-order $>1$ at weighted stages | yes (cluster pairs) | no | no |
| weak stage co-order of stage 2 | 7 | 6 | 6 |

## Findings

1. **Moenius's method follows Stepanov's design partway.**
   - The opening stages carry zero weight and their stage order increases (1, 2, 2).
   - Every weighted stage has the same stage order (3).
   - Column 2 is almost entirely zero, and $b_2=0$.
   - D(1) holds and $c_{13}=1$.
   - Stage 9 repeats stage 4's node and its column-2 entry, which is like Stepanov's repeated nodes.

   But there are three clear differences:
   - The weighted stages have stage order 3, which is below the $q\ge p/2-1=3.5$ threshold.
   - There are no counterpoised clusters: every weighted cluster has co-order 1.
   - The weight rule uses 9 distinct nodes and is only interpolatory. Stepanov uses an optimal rule
     on 6 nodes.

2. **Khashin's method has much less of this structure.** C(2) holds at every stage, stage 13 has
   order 3, and only $b_2=0$. Its weights sit on 11 distinct nodes, with one coincident pair
   ($c_9=c_{10}$). $b_3$ is very small. That fits Moenius's account: he moved from Khashin's family
   to the surface $b_3=0$ to get the more structured component.

3. **A near-collision in Moenius's method.** The weighted nodes $c_5=0.748$ and $c_{11}=0.75$
   are rational parameters he chose. They differ by 0.002, and their weights are
   $b_5\approx 6.79$ and $b_{11}\approx -6.54$, which nearly cancel. In Stepanov's language, the
   two stages behave almost like a two-stage cluster at a single node. Whether exactly
   $c_5=c_{11}$ is reachable on the same component was not tested.

## What this suggests for 12 stages and order 9 (untested hypothesis)

Neither 13-stage method uses Stepanov's full design. So the full design has not yet been tried at
order 9. Here is how it would count:
- The weight rule needs degree $\ge 8$. D(1) with $b_s\ne0$ forces $c_s=1$.
  - If $c=0$ is also weighted, 6 Lobatto nodes are needed ($2\cdot6-3=9$).
  - If $b_1=0$, a 5-node Radau rule that includes 1 suffices ($2\cdot5-2=8$).
  - Either way there are 4 interior nodes.
- An opening with stage orders 1, 2, 3, 3, 3 takes 5 stages, as in Stepanov's method.
- That gives at least $1+5+4+1=11$ stages: the $c=0$ stage, the opening, one stage per interior
  node, and the $c=1$ stage.
- 11 is below Butcher's bound $p+3=12$. So a 12-stage design of this type would have to duplicate
  exactly one interior node (one counterpoised pair), or else change the opening.

Whether one pair can absorb all the D-type conditions that remain at order 9 is the open question.
For order 10, Stepanov needed four pairs. At order 9, the conditions to absorb are those with
$|t|+|t'|\le 9$ rather than $\le 10$.
