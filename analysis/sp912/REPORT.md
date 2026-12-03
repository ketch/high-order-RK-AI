# Does the spine subsystem Sp(9,12) have solutions? (2026-12-03)

Report of the Sp(9,12) subagent, saved by the manager (the subagent could not write files). Manager's
spot-check: at all 7 saved Sp(9,13) solutions (`solutions_9_13/`), D(1) holds to at most
$4\times10^{-10}$, D(2) fails ($6\times10^{-9}$ to $2\times10^{-2}$) and $b_2\ne0$ in 5 of 7. Note that these
runs fixed $c_s=1$, so they are not evidence for $c_s=1$.

**Short answer.** Not settled. No solution was found: 0 successes in about 10,700 random starts with
the default solver, and 0 of 94 stage-removal attempts from 13-stage solutions. The same methods find
solutions in every calibration case that has them. The agent's judgment: Sp(9,12) is about 85% likely
to be empty. No algebraic computation finished, not even the known-empty calibration case Sp(7,8), so
there is no claim of emptiness over $\mathbb C$ or mod $p$.

## Notation

- (p,s) = (order, stages).
- Sp(p,s): the spine-tree conditions of orders 2..p for an explicit s-stage method with $c=A\mathbf 1$.
  Each reads $b^TZ_{m-1}\cdots Z_2c=z/m!$ with $Z_k\in\{A,C=\mathrm{diag}(c)\}$ and $z$ the product of
  the positions $k$ with $Z_k=C$.
- NS-LM: NonlinearSolve.jl `LevenbergMarquardt()` with geodesic acceleration.
- D(k): $b^TC^{k-1}A=b^T(I-C^k)/k$.
- Tags: **[source]** read in a paper; **[measured]** computed by the agent; **[own]** the agent's
  reasoning or judgment.

## 1. The two papers

### Zingg & Chisholm, Appl. Numer. Math. 31 (1999) 227–238

- [source] They treat $du/dt=Au-g(t)$ with $A$ constant (eq. (1), p. 227) and list the order
  conditions for p = 4, 5, 6 (eqs. (5), (8), (10)), all of the form $b^TA^kc^j$.
- [source] For p = 4 (p. 229): four conditions for linear homogeneous constant-coefficient problems,
  three more for inhomogeneous ones; the last, $b^TCAc=1/8$, "is associated with non-constant
  coefficients or nonlinearity".
- [source] Methods for this class: 4 stages/order 4 (low storage), 5/5, 6/6. No time-dependent
  coefficients, no spine trees, no stage bounds of their own; they cite Butcher 1985 for barriers.
- [own] Their class uses only the words $A^kC^j$, a strict subset of the spine words, and is much
  weaker than Sp (5 stages give order 5 there, while Sp(5,5) is empty).

### Butcher, SIAM J. Numer. Anal. 12 (1975) 304–315

- [source] Theorem 1.1 (p. 304): with $u_0=5$, $u_{n+1}=\lfloor(4u_n+2n+3)/3\rfloor$ (5, 7, 11, 17, 25,
  37, …), no explicit RK method with s stages and order $p\ge u_n$ exists unless $s>p+n$.
- [source] The proof uses only the tree set $T'$ (p. 306): the smallest set containing every
  $[\tau^{l+1}]$ and closed under $t\mapsto[t\tau^l]$, which is the set of spine trees of order ≥ 2.
- [source] It works with "generalized RK schemes" (3.1): a separate innermost node vector $d_i$,
  weighted orders (m,n) (eqs. (3.2)–(3.6)). Theorem 4.2: if every s-stage generalized scheme of order p
  is degenerate ($c_2=0$ and $c_s=1$), no generalized scheme with s+l stages and order p+l exists.
  Theorem 4.3 (rank argument) needs $p+2\le2s\le3p-5$.
- [own] Since only $T'$ is used, Theorem 1.1 holds for the spine system: Sp(p,p+n) is empty for
  $p\ge u_n$. So Sp(p,p) is empty for p ≥ 5, Sp(p,p+1) for p ≥ 7, Sp(p,p+2) for p ≥ 11 (e.g. Sp(11,13)),
  Sp(p,p+3) for p ≥ 17.
- [own] It does not settle Sp(9,12): n = 3 needs p ≥ 17; Theorem 4.3 does not apply (2s = 24 > 3p−5
  = 22); Theorem 4.2 cannot start from (8,11), because many Sp(8,11) solutions have $c_2$ between about
  0.001 and 0.16 (not degenerate).

### The spine/linear-problem correspondence [own derivation]

Apply RK to $y'=M(t)y$ with $M(t_0+\tau)=\sum_kM_k\tau^k/k!$. Then $y_1-y_0$ is a sum over sequences
$(k_1..k_r)$ of $h^m/(k_1!\cdots k_r!)\,[b^TC^{k_1}AC^{k_2}A\cdots AC^{k_r}\mathbf1]\,M_{k_1}\cdots M_{k_r}y_0$,
and the exact flow has the same expansion with $(b^T,A,C,\mathbf1)$ replaced by
($\int_0^1$, integration from 0, multiplication by $x$, 1). With free noncommuting $M_k$, each product
must match separately. Every word in $\{A,C\}$ of length $m-1$ occurs once, and words ending in A or C
give the same condition. Hence: **order p for all linear non-autonomous homogeneous systems (all
dimensions) ⟺ $\sum b=1$ and Sp(p,s).** An inhomogeneous term adds nothing; constant $M$ with
arbitrary $g(t)$ gives only the words $A^kC^j$ (Zingg–Chisholm's class).

## 2. Tools and calibration

### Tools (`analysis/sp912/`; copies in `~/rk_sp912/` on the workstation)

- `spinejit.py`: numba residual and Jacobian of Sp(p,s) in reduced unknowns ($c_2..c_s$, $a_{ij}$ for
  $2\le j<i$, $b_2..b_s$; 77 unknowns, 255 equations at (9,12)). Self-test against an independent
  tree computation: residual error 2e-16, Jacobian vs finite differences 6e-11. 0.43 ms per r+J at
  (9,12).
- `spine_ns.jl`: the same kernel in Julia with NS-LM (agrees bit for bit).
- `search_sp.py` (random-start LM, options to fix $c_s=1$ or $c_2$, Tikhonov, incremental weights),
  `gen_starts.py`, `remove_sp.py` (stage removal by continuation), `known13.py` (loaders),
  `genms.py` (msolve input in reduced variables, no sympy), `d1sys.py`, `d1poly.py`, `d1search.py`,
  `dims.py`, `ranks.py`, `diag.py`, `pareto.py`, `summarize.py`, launch scripts.

### Random-start calibration [measured]

"Clean" success: max|r| < 1e-11, max coefficient < 1e3, $c_2>10^{-4}$. Full table:
`logs/summary_table.txt`.

NS-LM with $c_s=1$ and $c_2$ fixed at random in [0.03, 0.3]:

| case | known status | clean successes |
|---|---|---|
| Sp(7,8) | empty (theorem) | 0/400 |
| Sp(7,9) | has solutions | 42/400 = 10.5% |
| Sp(7,10) | has solutions | 267/400 = 67% |
| Sp(8,10) | empty (theorem) | 0/200 |
| Sp(8,11) | has solutions | 160/400 = 40% |

`lm.py`/MINPACK, plain starts: Sp(8,11) 35/200 and 45/200; Sp(8,10) 0 and 0; Sp(8,12) 47/150.
Sp(9,13) (has solutions), NS-LM variants pooled: 12 clean of 2000 (about 0.6%). Wide starts (noise
added to A, b) hurt even at Sp(8,11) (0.25%) and were dropped.

Failure mode in the hard cases: LM drifts to infinity along exact degenerations ($c_2\to0$ with
$a_{i2}\sim1/c_2$; $b_s\to0$ with row $s\sim1/b_s$; one inner stage with a huge row and tiny column).
[own] The limits are Butcher-1975 generalized schemes.

### Stage-removal controls [measured]

Sp(8,12) → Sp(8,11) (positive control): 32 of 48 pairs succeed. Sp(8,11) → Sp(8,10) (negative
control): 0/32, best residual 1.3e-6.

### Algebraic calibration [measured, msolve 0.11 mod 65521]

Sp(4,4) is positive-dimensional and the basis contains $c_4-1$ (Butcher's Lemma 9); Sp(5,5) and
Sp(6,6) are empty (0.03 s, 0.6 s), as are their D(1) branches. Nothing larger finished within 32 GB:
full Sp(7,8) (51 GB, killed), Sp(7,8) with $c_8=1$ (cap after 54 min), full Sp(8,10) (cap after 38
min), D(1) branches of Sp(7,8) and Sp(8,10) (unfinished after 26 min at 16 and 21 GB). **Direct
Gröbner bases do not reach even the known theorem Sp(7,8) = ∅ within 32 GB.**

## 3. Sp(9,12): the evidence

### Random search [measured]

NS-LM, default starts: **0 of 10,700** (variants $c_s=1$ 4,500; log-uniform $c_2$ with $c_s=1$ 3,000;
plain 2,800; $c_2,c_s$ fixed 200; plain 200). 95% upper bound 0.028%, against 0.6% for Sp(9,13) with
the same solver and starts. Other arms, also 0 and uncalibrated at order 9: D(1) formulation 2,660
(0/390 even on Sp(9,13)), incremental 200, Tikhonov 37, wide starts about 1,160.

Residual signature, fraction of starts ending with max|r| < 1e-8:

| case | status | fraction |
|---|---|---|
| Sp(9,12) | ? | 0 of 10,700 (best 2.1e-8) |
| Sp(9,13) | has solutions | 0.13–0.38 |
| Sp(7,8) | empty | 0 |
| Sp(8,10) | empty | 0 |
| Sp(7,9) | has solutions | 0.46 |
| Sp(8,11) | has solutions | 0.61 |

### Stage removal [measured]

Continuation removal of stage $j$ from 13-stage solutions: 9 known order-9 methods × 5 stages, 0/45;
7 random Sp(9,13) solutions, 0/49 (best Sp(9,12) residual 9.5e-7). The $b_{13}\to0$ path keeps
$r\approx0$ while coefficients grow like $1/\tau$ (Khashin: max coefficient 5 → 790); other stages stall.
Log: `logs/remove_known13_laptop.txt`.

### Structure [own derivation + measured]

- **Dichotomy lemma.** If $c_s=1$, then $b^TA$ and $b(1-c)$, restricted to stages $1..s-1$, satisfy the
  same linear equations (Butcher 1965 Lemmas 2–3 restricted to spine trees). Hence D(1) holds unless
  $\{\mathbf1\}\cup\{v_w:|w|\le p-3\}$ fails to span $\mathbb R^{s-1}$; similarly for D(k).
- **Measured:** at every solution examined (Sp(8,11) random solutions; Khashin, Moenius, type A; 7
  random Sp(9,13) solutions) $c_s=1$ and D(1) hold; D(2) fails, with the rank deficiency the lemma
  predicts. **This contradicts `CASE_ANALYSIS_ASSESSMENT.md`** ("D(1) fails, defects up to 0.18").
- **Consequence.** On the generic branch ($c_{12}=1$ and spanning), Sp(9,12) is equivalent to D(1),
  $b^Tc=1/2$ and the 127 conditions whose leftmost letter is C: 138 equations in 76 unknowns
  (`genms.py d1=1`).
- **Rank-balance inequality (proved).** With $\rho(L)=\mathrm{rank}\{\mathbf1,v_w:|w|\le L\}$ and
  $\ell(M)=\mathrm{rank}\{b^Tu:|u|\le M\}$: $\rho(L)+\ell(p-2-L)\le s+\min(L+2,p-1-L)$. Equality holds at
  almost all measured solutions; it does not yet give a contradiction even at (8,10).
- **Dimensions.** Locally 11 at Sp(8,11), 12 at Sp(9,13); Sp(6,7) 5, Sp(7,9) 8.

### Conclusion [own]

No solution found; Sp(9,12) runs look like the known-empty cases. Confidence that it is empty: about
85%. Limits: a minimal-stage solution set could be small or have large coefficients; searches used
$c_s=1$ or bounded boxes; no algebraic confirmation at order ≥ 7. A proof over $\mathbb C$ is not
feasible with the tools tried; the pieces available are $c_s=1$ (likely a lemma), the D(1) dichotomy,
$c_{11}\ne1$ (Lemma 6 plus Sp(8,10) = ∅), then a branch analysis. Full proof: at most 20%.

## 4. Files and next steps

- Logs: `logs/summary_table.txt`, `logs/ws/` (per-start logs; msolve logs with peak memory),
  `logs/remove_known13_laptop.txt`. Solutions: `solutions_9_13/*.npy` (7 random Sp(9,13) solutions,
  reduced layout). Laptop scratch was lost in the power-off; `dims.py` and `ranks.py` reproduce the
  dimension and rank numbers.
- All the agent's workstation jobs are stopped.
- Suggested next steps: (1) algebra on smaller pieces (rational $c$ from solution clusters, or branch
  on which D(k)/span conditions fail), tested first on the $c_s=1$, D(1) branch of Sp(8,10); (2) prove
  "minimal s ⇒ $c_s=1$" for the spine system, starting with Sp(6,7); (3) long random walks on the
  12-dimensional Sp(9,13) set followed by bounded $b_{13}\to0$ continuation; (4) Butcher (2009), CAMQ
  17(3) 433–445 (already requested).
