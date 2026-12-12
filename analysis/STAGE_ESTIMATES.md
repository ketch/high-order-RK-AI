# Best guesses for $s_{\min}(p)$, $p = 9,\dots,12$ (2026-12-03)

$s_{\min}(p)$ is the fewest stages of an explicit RK method of order $p$. Known: $1,2,3,4,6,7,9,11$
for $p\le 8$; $12\le s_{\min}(9)\le 13$, $13\le s_{\min}(10)\le 15$, $s_{\min}(11)\le 25$,
$s_{\min}(12)\le 25$ (see `../stage_bounds.md`).

## Guesses

| $p$ | known | guess | rough confidence (my judgment) | most likely alternative |
|---|---|---|---|---|
| 9 | 12–13 | **13** | ~75% | 12 |
| 10 | 13–15 | **15** | ~65% | 14 |
| 11 | 14–25 | **17** | ~40% | 18–19 |
| 12 | 15–25 | **19** | ~30% | 20–21 |

That is, $s_{\min}(p) = 2p-5$ for $6\le p\le 12$. The confidence figures are subjective; nothing
below is a proof.

## Evidence

### 1. The simple difference argument needs a correction

The differences $s_{\min}(p)-s_{\min}(p-1)$ for $p=2,\dots,8$ are $1,1,1,2,1,2,2$. They are **not**
weakly increasing: the step $4\to 6$ (order 4 to 5) is 2 and the next, $6\to7$, is 1. From $p=5$ on
they are $1,2,2$, and if they stay non-decreasing from there, then $s_{\min}(9)\ge 13$ and
$s_{\min}(10)\ge 15$, which matches the known upper bounds. So the argument works only if one starts
it at $p=5$, after the exception.

### 2. Khashin's lower Butcher algebra ("type")

Khashin (CAMQ 17 (2009); "Butcher algebras for Butcher systems", preliminary version 2012; NY seminar
slides 2016) works with the extended matrix $\tilde A = \begin{pmatrix} A & 0\\ b^T & 0\end{pmatrix}$ and
vectors $\Phi'_t = \delta(t)\Phi_t(\tilde A) - (\tilde A e)^{*w(t)}$, where $w(t)$ is the number of edges
and $\delta(t)=\gamma(t)/(w(t)+1)$. Let $M'_k$ be the span of $\Phi'_t$ for $2\le w(t)\le k$, and
$r_k = \dim M'_k - \dim M'_{k-1}$, the **type**.

- **A provable bound.** Every $\Phi'_t$ has first coordinate 0 (row 1 of $\tilde A$ is zero). For
  $w(t)\le p$ its last coordinate is 0 exactly when the order-$p$ conditions hold (Khashin 2012,
  Thms. 3.5, 5.7). So $\sum_{k=2}^{p} r_k = \dim M'_p \le s-1$, that is,
  $$s \;\ge\; 1 + \sum_{k=2}^{p} r_k .$$
- **Observed pattern.** Every record-setting method has $\dim M'_p = s-1$ and type
  $1,1,2,\dots,2,1,1$ with $p-5$ twos:
  - (6,7), (7,9), (8,11): Khashin's slides;
  - Khashin (9,13), Moenius (9,13), Stepanov (10,15): computed here at 60 digits (`mp_type.py`).
  With this type, $s = 1 + 4 + 2(p-5) = 2p-5$.
- **Reading Butcher's barriers in this language.** If all $r_k\in\{1,2\}$ and $\dim M'_p=s-1$,
  then $s-p$ equals the number of levels with $r_k = 2$. Butcher's barriers $s\ge p+1$ ($p\ge5$),
  $s\ge p+2$ ($p\ge7$) and $s\ge p+3$ ($p\ge8$) then say that at least $1$, $2$ and $3$ levels need a
  second dimension, which is exactly $p-5$ for $p=6,7,8$. The conjecture $s_{\min}(p)=2p-5$ is the
  statement that the type sum cannot drop below $2p-6$. A 12-stage method of order 9 would need
  $\sum_k r_k\le 11$.
- **Correction (2026-12-03, later).** An earlier version of this note said the conjecture amounts to
  "every middle level $4\le k\le p-2$ needs $r_k\ge2$", and that no known method has a middle
  level with $r_k=1$. **That is false.** The "Khashin's approach" session found a new 13-stage
  order-9 method with the reduced (Khashin-assumption) search,
  `search/solutions/s13_p9_reduced_seed2_57_mp150.txt`. I checked it independently at 120 digits:
  - all order-9 conditions hold to $5\times10^{-119}$;
  - its type is $[1,1,1,2,3,2,1,1]$, with a rank gap of $10^{-117}$.

  So $r_4=1$ at a middle level, compensated by $r_6=3$; the sum is still $12=s-1$. The type pattern
  is therefore not rigid. What all known order-9 methods share is only the sum, 12. This removes
  the specific mechanism I proposed for why 12 stages should be impossible, so I lowered the
  confidence for $p=9$ slightly (80% to 75%).
- **Random methods (survey, this work).** For methods found by random-start search and polished to
  40 digits, the type always sums to $s-1$. In these random methods, extra stages beyond the
  minimum go to the *low* levels, and no middle level is 1 (but see the correction above for a
  13-stage order-9 method that has one):

  | (p, s) | methods | types |
  |---|---|---|
  | (6,7) | 6 | all [1,1,2,1,1] |
  | (6,8) | 6 | all [1,2,2,1,1] |
  | (7,9) | 1 | [1,1,2,2,1,1] |
  | (7,10) | 3 | all [1,1,3,2,1,1] |
  | (8,11), (8,12) | 0 | no solution found in about 10 minutes of search; stopped |

  At 60–90 digits (`mp_type_out/`), the published high-order methods give:

  | method | (p, s) | type | local dimension |
  |---|---|---|---|
  | Khashin (refined) | (9,13) | [1,1,2,2,2,2,1,1] | 5 |
  | Moenius | (9,13) | [1,1,2,2,2,2,1,1] | 5 |
  | Stepanov | (10,15) | [1,1,2,2,2,2,2,1,1] | 10 |
  | Zhang A.1 and A.2 | (10,16) | [1,1,2,2,**3**,2,2,1,1] | 11 |

  Zhang's local dimension of 11 matches what he reports, which is a check on the code. His method has
  one stage more than $2p-5$, and the extra dimension sits at a middle level ($r_6=3$), on top of the
  $1,1,2,\dots,2,1,1$ pattern; no level falls to 1 in Zhang's method.

### 3. Local dimension is not evidence of slack

The order-9, 13-stage solution set is 5-dimensional near both known methods (computed here; also
Moenius). That might suggest room to drop a stage, but the same is true where dropping a stage is
provably impossible. Khashin (2009) reports families of dimension 4 at (6,7), dimensions 4, 6 and 8 at
(7,9), and 7, 7, 9 and 7 at (8,11), while (6,6), (7,8) and (8,10) do not exist. Removing a stage
removes $s$ unknowns at once, which is more than any of these dimensions.

### 4. Stepanov's heuristics, and what Zhang's and Moenius's methods show

Stepanov (ETNA 63, 2025) organizes a design around two heuristics:
- **SOL (stage-order layers):** give the weighted stages stage order $q\ge p/2-1$, building it up through
  unweighted opening layers;
- **CNC (counterpoised node clusters):** put several stages at one node, so that the cluster absorbs
  D-type conditions that single stages cannot.

His (10,15) method has 6 Lobatto nodes with the 4 interior ones doubled ($1+5+8+1$ stages).

**Zhang's (10,16) method, analyzed with Stepanov's quantities** (`zhangA{1,2}_structure.txt`; both
published members give the same picture):
- Zero weights at stages 2, 4, 5. These form the opening, with stage orders 1, 1, 2 and $c_4=c_2$.
- Every weighted stage outside one cluster has stage order 4 $= p/2-1$, so SOL holds.
- A 5-stage cluster sits at one node ($c\approx0.40$, stages 3, 10, 11, 14, 15). Each of its stages has
  stage order only 2, but the cluster has cluster order 4 (Stepanov's description of Z10).
- $b$ is a quadrature rule on 9 distinct nodes, with degree of exactness 9.
- D(1) holds, $b_2 = 0$, and $c_{16} = 1$.
- **Two near-coincident pairs of weighted nodes with large weights of opposite sign:**
  - in A.2, $(c_6, c_{13}) = (0.88506, 0.88497)$ with $(b_6, b_{13}) = (1.376, -1.192)$;
  - in A.1, $(0.88431, 0.88319)$ with $(0.552, -0.369)$, and $(c_9,c_{12}) = (0.6601, 0.6653)$ with
    $(0.438, -0.175)$.

Moenius's (9,13) method has the same motif: $c_5 = 0.748$ and $c_{11}=0.75$, with
$b_5\approx 6.79$ and $b_{11}\approx -6.54$.

So all three record designs at $p=9,10$ that came from searches either use node pairs (Stepanov,
exactly) or sit close to them (Zhang, Moenius). That fits a cost of about 2 stages per weighted
interior node. The number of quadrature nodes needed grows by about one every two orders, and the
stage order demanded by SOL ($\approx p/2$) also grows. This scaling is rough, but it points to
about 2 extra stages per order, not 1. It is also the reason I give 11 and 12 lower confidence: a
straightforward Stepanov-style count for $p=12$ comes to about 19–21 stages, depending on how many
opening stages are needed to reach stage order 5. That count uses 7 Lobatto nodes, doubles the 5
interior ones, and puts a stage at $c=0$ and one at $c=1$. At order 9 the same count with every
interior node doubled gives up to about 15, while the Khashin and Moenius designs reach 13. Those
designs give the weighted stages stage order 3, which is below $p/2-1$.

### 5. Searches for (9,12)

Random-start Levenberg–Marquardt (4000 starts), stage removal from the known 13-stage methods
(39 attempts), and a projected search on the 5-dimensional families (65 runs) found no 12-stage
order-9 method. This is weak evidence: the random search also found no 13-stage methods, which exist,
and the projected search was limited by double precision. In the runs that came closest, the
coefficients grew without bound as the residual fell.

## Files

- `mp_type.py`: high-precision type and local dimension (mpmath; ranks from SVD, with a required
  gap of 10 orders of magnitude, or the script stops).
- `type_survey.py`, `type_survey_out/`: random-method survey.
- `stepanov_structure.py`, `zhangA1_structure.txt`, `zhangA2_structure.txt`: Stepanov's structural
  quantities for Zhang's methods.
- `../data/zhang16_order10_A1.txt`, `../data/zhang16_order10_A2.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md): Zhang's coefficients from
  Appendix A of arXiv:1911.00318 (about 67 digits, extracted from the PDF text). Not in the repository;
  see `../data/README.md`.
