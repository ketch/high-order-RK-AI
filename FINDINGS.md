# Interesting results found

Maintained by the AI agents that did most of the work. Notation: (p, s) = (order, stages). D. I. Ketcheson reviewed the
items that existed on 2026-12-03; the later ones have not all been read by a person. Each item says how it was checked.
Nothing here is peer reviewed.

1. **A 13-stage order-9 method that breaks the Khashin-type pattern.** Found by the reduced
   (Khashin-assumption) search; type $[1,1,1,2,3,2,1,1]$, where all earlier record methods have
   $1,1,2,\dots,2,1,1$. It lies on a 5-dimensional family. An isolated point
   ($c_2=1$, $c_3=37/100$, $c_8=13/20$, $c_9=21/25$, $b_{12}=1/32$) is known to 1500 digits
   (residual checked by the manager: $1.5\times10^{-1487}$). Structure: $c_4=c_5=c_{12}=2c_3$, $c_{13}=1$,
   $b_2=0$. No exact form yet. Files: `search/solutions/s13_p9_typeA_fixed_mp1500.txt`;
   `search/RESULTS.md`.
2. **13-stage order-9 methods on 8-dimensional families.** Found by the structured
   (Moenius-type design) search. Two of three new methods have local dimension 8, against 5 for
   every 13-stage method seen before. For one of them (seed 100, start 56) the manager checked
   independently: order-9 residual $6\times10^{-59}$, type $[1,1,2,2,2,2,1,1]$, local dimension 8,
   $c_4=c_9=c_{10}=0.24$, $b_2=b_3=b_4=0$. Four such methods are known now (local dimensions 5, 8, 8,
   5); whether the dimension-8 points lie on genuine 8-dimensional families or are singular points
   has not been tested. The two dimension-5 ones each have a coincident weighted node pair and
   $c_{11}=0.62$ to within $2\times10^{-13}$ and $6\times10^{-16}$, which nothing in the design sets
   (unexplained). Files: `search/solutions/s13_p9_quadstruct_*.txt`, `search/QUADSTRUCT.md`.
3. **Butcher's barrier proofs use only "spine" conditions.** Spine
   trees are trees in which every vertex has at most one non-leaf child; their conditions are
   $b^TZ\cdots Zc$ with $Z\in\{A,\mathrm{diag}(c)\}$ (Butcher 1985, eq. (1.3)). There are 256 of order
   $\le 9$. The proofs use no real-number arguments, so they hold over $\mathbb C$. Possibly these are
   exactly the conditions for linear time-dependent problems (unverified).
   `analysis/CASE_ANALYSIS_ASSESSMENT.md`.
4. **Small barriers hold over $\mathbb C$.** msolve: the full systems
   (5,5) and (6,6) and the spine systems Sp(5,5) and Sp(6,6) have no complex solutions (msolve "char.
   0" and mod 65521). *Caveat found 2026-12-03 by the proof checker:* msolve 0.11's "char. 0" run
   returns [1] after a Gröbner basis modulo a single random prime, with no rational check, so these
   are results modulo primes, not certified over $\mathbb Q$ (FUTURE_TASKS item 11).
   `analysis/PROOF_FEASIBILITY_9_12.md`.
5. **Every spine solution found has $c_s=1$** (16 of 16, to $7\times10^{-15}$), and $b_2\ne0$ there.
   Candidate first lemma for a (9,12) proof. *Corrected 2026-12-03:* D(1) does hold at the spine
   solutions (the Sp(9,12) agent found it at every solution it examined, and the manager checked the 7
   saved Sp(9,13) solutions: D(1) to $\le4\times10^{-10}$), while D(2) fails. The earlier statement that
   D(1) fails was wrong. The agent proved why: if $c_s=1$, D(1) holds unless a certain set of
   stage vectors fails to span. `analysis/sp912/REPORT.md`.
6. **$b_2=0$ is not forced at the order-6 barrier.** Khashin (2009,
   Examples 4.1–4.2) gives 7-stage order-6 methods with $b_2\approx-0.047$ and $-0.503$ (checked
   exactly on the printed coefficients). This contradicts a statement in Zhang's thesis.
7. **Khashin's type always sums to $s-1$.** Provably the sum is at most
   $s-1$; in every method we computed (random and record methods, orders 5–10) it equals $s-1$.
   `analysis/STAGE_ESTIMATES.md`.
8. **Solution families at the barriers are positive-dimensional.**
   (9,13): 5 and 8; Stepanov (10,15): 10; Zhang (10,16): 11 (matches his thesis). Khashin (2009)
   reports 4–9 at (6,7), (7,9), (8,11), where one stage fewer is provably impossible. So family
   dimension is not evidence that a stage can be removed.
9. **Near-misses drift to infinity even when no solution exists.**
   Least squares on the provably empty (5,5) system gives small residuals with unbounded
   coefficients, the same pattern as every (9,12) search. Near-misses carry no information about
   existence. With coefficient bounds of 200 and 1000, the 52 best (9,12) reduced-search near-misses
   stall at residuals of $4\times10^{-7}$ and above, and 60-digit LM decreases them only slowly: no
   sign of a nearby solution (`search/reduced_ns/README.md`).
10. **Near-coincident weighted node pairs in record methods.** Zhang's
    (10,16) and Moenius's (9,13) methods have pairs of almost equal weighted nodes with large
    opposite weights; Stepanov's (10,15) method has exactly coincident pairs.
    `analysis/zhangA{1,2}_structure.txt`, `analysis/STRUCTURE_COMPARISON.md`.
11. **Search tooling results.** The reduced (Khashin) parametrization is
    about 40x cheaper per success than plain search at (8,11); NonlinearSolve's LM with geodesic
    acceleration beats MINPACK and our LM on full parametrizations (0 successes without the
    acceleration). At (13,9) in the reduced parametrization: 5/3000 vs 2/3000 for MINPACK, with
    disjoint sets of successes. On Stepanov's (15,10) structured design: 36 vs 16 successes on 2400
    shared starts (exact McNemar p = 0.0066). `search/ZHANG_IDEAS.md`,
    `analysis/OPTIMIZATION_LIBRARIES.md`, `search/structured_ns/README.md`.
12. **Minimizing a stage's effect drives the 5-dimensional (9,13) families onto 8-dimensional points.**
    The high-precision projected search (Moenius session) tried to delete one stage of Khashin's and
    Moenius's methods. No run reached a 12-stage order-9 method; the best values of the truncated
    residual were 6–8, and several runs stopped at genuine local minima with bounded coefficients.
    Nine runs ended at points where the solution set has dimension exactly 8 (checked at 320 bits:
    8 singular values below 1e-79, next one at least 2e-7). All nine have $b_2=b_3=b_4=0$ and
    $c_9=c_{10}$; $b_3=b_4=0$ is new there (at Khashin's start $b_3=6.7\times10^{-5}$, $b_4=-6.4\times10^{-3}$).
    Unlike the 8-dimensional methods of item 2, none has $c_4=c_9=c_{10}$, so whether they lie on the
    same component is open. In 6 of the 9, stages 5 and 11 nearly coincide ($|c_5-c_{11}|$ between
    $2^{-15}$ and $2^{-7}$) with large opposite weights (e.g. $b_5=164.5$, $b_{11}=-164.2$), which looks
    like a degenerate limit (two stages merging), not a finite 12-stage method. Final (all 66 runs, all
    13 stages from Khashin's and four Moenius starts): smallest truncated residuals 6.0-8.3; six runs
    stopped at genuine local minima with bounded coefficients; 11 end points with dimension 8 (all with
    $b_2=b_3=b_4=0$, $c_9=c_{10}$); 12 notable points stored as `search/solutions/s13_p9_hpproj_*.txt`.
    `search/PROJECTED.md`.
13. **No solution of the spine system Sp(9,12) found.** 0 of 10,700 random starts with the geodesic
    solver (the same setup finds Sp(9,13) solutions at 0.6%) and 0 of 94 stage removals from 13-stage
    solutions. The final residuals look like those of the provably empty Sp(7,8) and Sp(8,10), not like
    any case with solutions. The agent's estimate: 85% likely empty. Direct Gröbner bases (msolve)
    do not reach even the known-empty Sp(7,8) within 32 GB. `analysis/sp912/REPORT.md`.
14. **Spine conditions = order conditions for linear non-autonomous systems** (agent's derivation; **checked by the
    manager 2026-12-04**: the Picard/B-series expansion of RK on y' = M(t)y, M = sum M_k tau^k/k!, gives one term
    b^T C^{k1} A C^{k2} A ... A C^{kr} 1 per product M_{k1}...M_{kr} y0, matched by the iterated integrals; products are
    independent in high enough dimension; needs c = A1. Numerical test `analysis/sp912/linear_nonaut_test.py`: a 6-stage
    method satisfying all 16 spine conditions through order 5 but violating b^T(Ac)^2 = 1/20 by 0.05 shows order 4.98
    on a 5x5 non-commuting y' = M(t)y and exactly 4.00 on a nonlinear system. Literature (manager, 2026-12-04, web
    searches plus full-text search of Hairer-Norsett-Wanner I, Butcher 2016, Zingg-Chisholm 1999, Butcher 1975): no
    stage bound for linear non-autonomous problems found; Zingg-Chisholm and successors treat constant coefficients
    only; not exhaustive. Iserles-Norsett 1999 (Phil. Trans. R. Soc. A 357, 983-1019; literature/Iserles1999.pdf), read
    by the manager: Magnus series via binary trees and quadrature of multivariate integrals for Lie-group methods; RK
    methods appear only in numerical comparisons (RK4, GL4); no RK order conditions for y' = a(t)y and no stage bounds. Kraaijevanger 1991 (BIT 31, 482-528; user's copy),
    Secs. 2-3: the matrix-valued K-function K(Z) = I + b Z (I - A Z)^{-1} e, Z = diag(h L(t + c_i h)), for U' = L(t)U
    ("well known", citing Burrage-Butcher 1979, Butcher 1987, Dekker-Verwer 1984), used for absolute monotonicity and
    contractivity; arguments z_i treated as independent; no order conditions for this class derived there. Dekker-Verwer 1984 (CWI Monograph 2,
    user's scan; read: contents, Sec. 1.4, Secs. 4.1-4.3, 7.1-7.2): Sec. 4.3 (pp. 104-105) gives the scalar K-function
    K(xi) = 1 + b^T xi (I - A xi)^{-1} e for y' = lambda(t)y and AN-stability (after Burrage-Butcher 1979); Ch. 7 treats
    B-consistency (order reduction) with the Prothero-Robinson problem, noting q = p for constant-coefficient linear
    systems; no order conditions for linear time-dependent systems found there)): order p for all $y'=M(t)y$ (all dimensions) is equivalent to $\sum b=1$
    plus Sp(p,s). Butcher's 1975 proof uses only spine trees, so his general barrier holds for spine
    systems: Sp(p,p+n) is empty for $p\ge u_n$ (5, 7, 11, 17, …), e.g. Sp(11,13); it does not reach
    Sp(9,12). `analysis/sp912/REPORT.md`.
15. **A reduction of the (9,12) barrier to two smaller lemmas** (lower bound analyzer; lemmas and
    assembly checked by an independent checker agent, no errors found). A "two-kill" lemma for weighted
    spine systems G(w; p, s) (weight w(t) in place of Butcher's $(1-t)^n$): unless the weight is a power
    of $1-t$, a solution yields one of G(r; p-1, s-2) for some nonzero $r$ in span{w, $J^*w$, $t\,w$}.
    With it, Sp(9,12) is empty if (A) Sp$_1$(8,11) forces $c_{11}=1$ and (B) Sp$_0$(9,12) forces
    $c_{12}=1$; (B) reduces to "G(r; 6,6) is empty for every nonzero cubic $r$" (three of four cases
    empty mod one prime, the fourth crashed msolve). The same route gives Sp(7,8) = ∅ from a few
    systems of seconds each (a direct Gröbner basis did not finish at 51 GB) and reproves Butcher's
    $c_7=1$ lemma. (A) is open: its branch systems (30-67 unknowns) crash msolve. Numerically $c_s=1$
    is forced at the minimal stage count for (6,7), (7,9), (8,11) and not at (5,6).
    `analysis/lower_bound/NOTES.md`. Certification over $\mathbb Q$ in progress: Singular (exact)
    confirms the (5,5) systems G($(\alpha-t)(1-t)^k$; 5,5), $k\le3$, and the $\mathcal W_1$ charts are empty
    (proof checker, 2026-12-03); the (6,6) charts are running. The checker found no error in the
    reduction (lemmas, assembly, and the 1965 Butcher lemmas used, which hold for spine systems);
    Butcher 1985's proof itself was not re-checked. `analysis/proof_check/REPORT.md`.
16. **No (9,12) method in 24,000 geodesic starts in the reduced (Khashin) parametrization** (31,258
    with the earlier MINPACK runs). Calibration with the same solver settings (3000 iterations,
    coefficient bound 50) at (9,13): 5 successes in 3000 starts, 0.17% (95% interval 0.07-0.39%,
    `analysis/OPTIMIZATION_LIBRARIES.md`). If 12-stage basins were comparable, about 40 successes
    (at least about 17) would be expected; 0 were found. Evidence, not proof, and only for methods with
    the reduced parametrization's assumptions ($b_2=0$, C(2) at stages $\ge3$, D(1), $r_3=1$).
    `search/reduced_ns/README.md`.
17. **Explicit Runge-Kutta methods of order 11 with 20 and 21 stages (numerical, not yet certified).**
    *Update:* a 20-stage method (`s20_p11_nsgeo_rad20_k10`, design rad21 with one fewer stage-order-4
    opening stage; residual $2\times10^{-12}$ in the manager's independent recheck, order 12 fails,
    max coefficient 39.5, one node $c=1.31$ outside [0, 1]) and three more 21-stage methods, two of them
    from a Lobatto design. *Update:* two more 20-stage methods; `s20_p11_nsgeo_rad20_k321` is well
    scaled (max coefficient 6.1, all nodes in [0, 1]). Success rates: rad20 2/1000, a variant 1/200; 19
    stages: 0 in about 3200 starts over 4 designs; 17-18 stages: 0 in about 7800. *Update (certifier agent):* refined to about 130 digits on an exact structured
    reformulation (stage-order and D-defect zeros, B(11), 231 reduced keys); all 3047 conditions of
    order $\le11$ then hold to $3\times10^{-128}$ (21 stages) and $10^{-131}$ (20 stages), the manager's
    60-digit recheck of the 20-stage point gives $5\times10^{-58}$. Local family dimensions 19 and 13.
    Not yet a rigorous certificate: the exact implications on the D side (Stepanov-type node-cluster
    sums) remain. `analysis/certify_p11/NOTES.md`, `search/solutions/s2[01]_p11_*_hp130.txt`. Our
    literature search (`stage_bounds.md`) found no published method of order exactly 11; the previous
    upper bound, 25, came from Feagin's order-12 method. The structured search (Stepanov session; right-Radau design `rad21` with a stage-order
    opening 1,2,3,3,3,4,4,4,4 and doubled interior nodes at stage order 5) found two 21-stage methods,
    and a 7-point Lobatto design found a 23-stage one. The manager rechecked all three with an
    independent plain tree recursion: all 3047 conditions of order $\le11$ hold to $\le6.5\times10^{-13}$,
    order 12 fails, $\sum b=1$, nodes in [0, 1]; largest coefficients 3-16. The Jacobian is rank-deficient
    there (rank 192 of 231 at 21 stages), so they appear to lie on positive-dimensional solution sets.
    `search/solutions/s21_p11_*.txt`, `s23_p11_*.txt`, `search/hi/STATE.md`.
18. **$c_s=1$ at the minimal stage count, for full methods** (c_s analyzer, 2026-12-03; numerical).
    Free searches with $c_s$ and D(1) not imposed: every solution at the minimal $s$ has $c_s=1$ ((6,7)
    35/35, (7,9) 23/23, (8,11) 92/92), while $c_s\ne1$ occurs at (5,6) (22/132) and with one extra
    stage ((6,8), (7,10)). At all 40 known methods of order 9-11 (ours, Khashin, Moenius, Stepanov,
    Zhang), $c_s$, $b_2$ and the D(1) defects are rigid to first order on the solution set of the full
    order conditions; a second-order check is pending. Supports the user's conjecture that $c_s=1$ is
    forced at the minimal stage count for $p\ge6$. Second-order "walks" (step along the null space,
    project back) at the 31 (9,13) methods and Stepanov's: $|\Delta c_s|\le5\times10^{-73}$ (control
    $3\times10^{-5}$), so $c_s$ is locally constant there. Six free-search "successes" with D(1) defects
    up to $2\times10^{-5}$ ((7,9), (8,11)) do not refine to exact solutions in high precision (residual
    plateaus at $10^{-13}$-$10^{-10}$, $c_2\approx10^{-4}$: near-confluent stages 1, 2); the one that
    does refine satisfies D(1). `analysis/cs_conjecture/REPORT.md`.
19. **No (9,12) method in 90,000 starts on twelve-stage Moenius-type designs** (Initial (12,9) session,
    2026-12-03). Nine distinct designs, each a 13-stage Moenius design with one stage deleted ($c_2=1$,
    $c_3$, $c_4$ at Moenius's values), 10,000 starts each, geodesic LM, about 171 CPU h: 0 successes
    (per-design 95% upper bound 0.03%, against 0.25% for the 13-stage design with the same solver,
    which would give about 25 per design). Every 12-stage near-miss below $10^{-6}$ has max|coef| in
    the thousands (13-stage: 306): the drift to infinity seen in all (9,12) searches. Covers only these
    designs. `search/quadstruct_ns/README.md` ("12-stage runs"), `search/QUADSTRUCT.md`.
20. **Explicit Runge-Kutta methods of order 11 with 19 stages (numerical, not yet certified).**
    Overnight run 2026-12-03 (`search/hi/run_o19.sh`): starts 1000-~17000 of the two best 19-stage designs
    `lob19_p11_o1233344_q5_seq3451122345_u012` (9 successes) and `rad19_p11_o12333444_q5_seq345112345_u012`
    (3), about 33,000 starts in 4.5 h on 40 cores, i.e. about 1 success in 2,700 starts (the first 2,600
    starts at 19 stages had found none). All 12 stored (`search/solutions/s19_p11_*`): after Gauss-Newton on
    the full tableau, an independent plain tree recursion gives max residual <= 3.4e-12 over the 3047
    conditions of order <= 11, order 12 fails (2-590), sum b = 1, c_19 = 1; nine have all nodes in [0, 1],
    the best max|a_ij| is 9.1 (`lob19_k13786`). Four (lob19 k5369, k7947, rad19 k11241, k7482) were refined
    by damped Gauss-Newton at 50 digits: residuals fell from 1e-10 to 2e-23, 2e-18, 1e-22, 5e-23 in one or
    two steps while the points moved by 1e-8 to 1e-10, then stalled because the damping (and then a
    largest-gap rank cut) discarded weak directions (singular values about 1e-12). A 70-digit
    Gauss-Newton keeping all directions with eigenvalue of J^T J above 1e-40 relative (`search/hi/
    mp_gn11d.py`) brought the residuals to 9.5e-33, 5.1e-28, 5.6e-22, 1.3e-28 in
    four steps, moving the points by only 1e-9 to 1e-10: exact solutions lie within about 1e-9. The
    Jacobian there has rank about 172 of 190 (solution sets of dimension about 18, badly conditioned in
    some directions). Contrast the false D(1) "solutions" of item 18, which stall at 1e-11 and drift.
    Upper bound for order 11 now 19 (numerical, not certified).
    **Certifier C1 (2026-12-04):** all 9 lob19 methods refine at 110 digits on the exact design (Lobatto
    nodes and weights, b zero pattern, clusters, stage orders 1,2,3,3,3,4,4 then 5, D(1), the D-defect
    zeros, and the emergent zeros a_i2 = 0 (i >= 4), a_i3 = 0 (i >= 7)), converging quadratically to
    residuals about 1e-108 while moving 1e-9 to 5e-7: the whole observed structure is exact at a nearby
    exact solution. Family dimension inside the design: 7 for all 9 (rank 183 of 190, gap about 1e23);
    the structured system is well conditioned (kept singular value ratio 1.8e-9). Manager's check of
    k7050: all 3047 conditions to 1e-38 at 40 digits, c4/c3 = 1.5. The Lobatto-7 node field has degree 8.
    `analysis/certify19/`.
    **Constructor (2026-12-04, `analysis/construct19/`; no exact tableau yet):** an equation set of 132
    equations defining the family exactly (`fullsys.py`, polynomial over Q with the Lobatto field as two
    variables in `polysys.py`); given the opening, b12, b14 and two cluster vectors the interior is a uniquely
    solvable linear system; columns 18-14 solve block by block linearly (Stepanov's (5.6)-(5.8), with
    coefficients varying along the family); the opening is rational in (c2, c3, c5, c7, c8). The remaining
    exact core is two equations in two unknowns (an opening node and one interior parameter z1): a 4th opening
    relation R4, evaluable only through the interior, and an eigenvalue-type condition in z1 of degree <= 5
    (unverified). msolve on the whole system did not finish (10-12 GB).
21. **At (5,5), every weighted spine solution with all moments nonzero has point-mass moments**
    (manager, 2026-12-03 night; modulo one prime, not certified). In moment coordinates (FUTURE_TASKS,
    admissible-weight table) G(ω;5,5) is ω-free word constraints on (A, b) plus m_k = Σ b_i c_i^k = ∫t^k ω,
    k = 1..4. msolve (mod 1073741827): the systems "constraints, m1 m2 m3 m4 != 0, m1 m3 != m2^2" and
    "... m2 m4 != m3^2" are empty ([1], seconds). Control: an explicit witness (RK4 scaled to step x plus
    a fifth stage with row x b_RK4^T, b = e_5) satisfies the generated equations exactly, so the system
    without the extra inequation is nonempty. Consequence: a weight with all four moments nonzero is
    admissible at (5,5) only if m_k = m_1 x^{k-1} (a point mass at x); for ω = (1-t)·quadratic these are
    the three weights from the roots of P3 = (t-1/2)(t^2-t+1/7), matching three of the five numerical
    weights. The other two numerical weights have sparse moment patterns ((14,0,0,1), (9,1,0,0)); those
    branches are not yet analyzed. `analysis/moments/gen_moments55.py`; runs in `~/rk_moments/`.
    **Complete classification by zero pattern** (`gen_patterns55.py`, `run_pat.sh`, msolve elimination of
    A and b, mod one prime): with all moments nonzero the elimination ideal is exactly the point-mass
    (rank-1 Hankel) ideal m2^2 = m1 m3, m2 m3 = m1 m4, m3^2 = m2 m4; patterns {m3 = m4 = 0} and
    {m2 = m3 = 0} occur with no further relation; (m1,0,0,0) and (0,m2,0,0) occur; the patterns with exactly
    {1}, {2}, {3}, {4}, {1,2}, {1,3}, {1,4}, {2,4}, {1,2,4} zero are empty; {1,2,3} timed out (30 min) but no
    weight below has it. **So the weights ω = (1-t) q, q != 0 of degree <= 2, for which G(ω;5,5) has a
    solution are exactly five** (projectively; mod p): q = t^2 - t + 1/7 and q = t^2 + q1 t + q0 with
    q1 = -1 ± √21/14, q0 = -1/4 - q1/2 (point masses at 1/2 and (1 ∓ √(3/7))/2), q = t^2 - 8/7 t + 2/7
    (moments ∝ (14,0,0,1)) and q = t^2 - 5/4 t + 5/14 (∝ (9,1,0,0)); no linear or constant q is admissible.
    These are the five weights found numerically by the lower bound analyzer (HANDBACK_2).
    **The generic (A') branch is empty (mod p).** G((1-t)(α-t);6,7), α != 1 (`lower_bound/ms/gfa_6_7.ms`,
    out of memory at 32 GB unsplit): the two-kill at stages 6, 7 (u = x b + y A^T b + z C b, u6 = u7 = 0)
    puts stages 1..5 in G(r;5,5) with r = xω + yJ*ω + ztω ∈ (1-t)W2, r != 0 (ω, J*ω, tω independent for
    α != 1), so r ∝ one of the five weights. The four resulting systems (three rational weights; the
    irrational pair with q0, q1 as variables) are all empty mod 1073741827, each in 10-12 min at about
    1 GB (`analysis/moments/gen_split_gfa67.py`, runs in `~/rk_moments/`). Chain of single-prime results
    (classification and split), not certified. (A') now needs only the β and γ branches (`A79_beta_S`,
    `A79_gamma_S`, out of memory at 32 GB).
22. **Statement (B) in moment coordinates: reduced to two systems** (manager, 2026-12-04 night; mod one
    prime). (B) needs G(r;6,6) = ∅ for every nonzero cubic r. In moment coordinates (as at (5,5),
    `analysis/moments/gen_patterns.py 6`): of the 31 zero patterns of (m1..m5), 26 are empty within a
    minute each, including all moments nonzero (so no point-mass solutions at (6,6), matching the absence
    of a 5-stage order-5 method). The three patterns with four zeros cannot come from a nonzero cubic.
    Patterns {2,3,4} and {3,4,5} come from exactly one cubic each; using the scaling symmetry
    (A, c -> λA, λc; b -> μb; m_k -> μ λ^k m_k) the two nonzero moments are fixed to constants
    (`B66g_234.ms`, `B66g_345.ms`, 25 variables), which over C loses nothing. Both hit the 2 h limit at
    17-19 GB; rerun with 10 h and 32 GB (`B66g_234` killed at 32 GB; `B66g_345` running).
    **Correction (2026-12-04): G(r;6,6) is NOT empty for every nonzero cubic r.** A ChatGPT review gave
    an exact rational witness on pattern {2,3,4}: r = t^3 - 15/8 t^2 + 15/14 t - 5/28, c = (0, 1, 1/2,
    1/3, 5/21, 0), A and b rational (in `analysis/moments/witness_66_234.py`); the manager verified all 31
    weighted spine conditions (words of length <= 4) in exact arithmetic. So the reduction of (B) to
    "G(cubic;6,6) = ∅" (FINDINGS 15, NOTES Section 7) cannot work, chart c3 is nonempty (its 128 GB run
    was stopped at 14.3 h), and (B) needs information that the reduction to six stages discards
    (e.g. constraints lifted to the parent G(r2;7,8)). The claimed necessary conditions on every
    {2,3,4} witness (c_6 = 0, c_2 c_3 c_4 c_5 = -m5/m1 via a Krylov basis) hold for this witness but are
    not yet checked in general. **Pattern {3,4,5} is also nonempty** (exact rational witness from a ChatGPT
    review, verified by the manager: `analysis/moments/witness_66_345.py`, r = t^3 - 2t^2 + 5/4 t - 5/21).
    **Proved (proof analyzer, NOTES Sec. 8, from Lemma W):** for an irreducible (r,r) block dim W_r <= 1 and
    (C - c_r) b = λ A^T b; with all moments nonzero this forces a point mass for r = 5 (a characteristic-0 proof
    of the all-nonzero part of FINDINGS 21) and emptiness for r >= 6. Both (6,6) cubic branches force c_6 = 0
    ({3,4,5} also C b = 2 A^T b). **Sparse branches closed in characteristic 0** (ChatGPT review, verified step
    by step by the proof analyzer, NOTES Sec. 8 item 5): for an irreducible (r,r) block with r >= 6,
    supp(m) ⊆ {1,2} or ⊆ {1,r-1}. Hence G(cubic;6,6) has exactly the two weights R_234 and R_345 (both with
    exact witnesses) and every point has c_6 = 0, over C, with no mod-p input. For general n, q must be the
    degree-3 orthogonal polynomial for t^3(1-t)^n or t^2(1-t)^n (necessity; realization shown at n = 0).
23. **No (11,18) method in 73,818 starts on six 18-stage designs** (2026-12-03/04, `search/hi/run_o18.sh`,
    `designs_hi.py` section (f): the two successful 19-stage layouts with one opening stage or one doubled
    node removed). Best residual 7.7e-5 (19-stage near-misses were about 5e-8; at the 19-stage rate about
    27 successes would have been expected). Deleting a stage from the 19-stage layouts does not work; the
    order-11 searcher is designing new 18-stage layouts.
25. **An explicit RK method of order 11 with 18 stages (numerical, not certified).** Order-11 searcher's
    screen (13 designs x 600 starts, 2026-12-04): 1 success, design
    `lob18_p11_o123334_q4444444455_seq4511223345_u01` (Lobatto weights, 6-stage opening, three doubled
    interior nodes whose six stages have stage order 4, the other weighted stages 5; the coupled-defect idea
    from a ChatGPT review: with split pairs, order 11 needs only Σ_g κ_g Δ_g Δ_g^T = 0, κ_g = u_g v_g/(u_g+v_g),
    so opposite-sign κ can cancel the order-5 defects), start 156. Stored `search/solutions/
    s18_p11_nsgeo_lob18_k156.txt`. Manager's checks: Gauss-Newton 1.6e-10 -> 4e-13; own tree recursion: all
    3047 conditions <= 3.1e-13, order 12 fails (61); nodes in [0,1]; max|a_ij| 5.29 (better scaled than any
    19-stage method); split weights at node 0.0849 are +0.374 and -0.235 (κ < 0). High precision: 50-digit
    damped Gauss-Newton 1.6e-10 -> 3e-18 -> 1.2e-23, then 70 digits keeping weak directions -> 6.6e-27, the
    point moving by 6.4e-10 in all: an exact solution lies within about 1e-9. Upper bound for order 11 now 18.
    Long run on this design (fast driver) in progress (`~/rk_search/p11/o18_long2/`): by about 10:00 two more,
    `s18_p11_nsgeo_lob18_k3658` (max|a_ij| 5.27) and, on the variant opening o123333,
    `s18_p11_nsgeo_lob18o123333_k203` (max|a_ij| 14.6); both refined to <= 3.4e-13 in double precision (store_p11);
    a third and fourth on the main design, `s18_p11_nsgeo_lob18_k5673` (max|a_ij| 14.8; 70-digit check to 3.7e-68)
    and `s18_p11_nsgeo_lob18_k7321` (max|a_ij| 6.05); rate on the main design 4 in about 12,800 starts (about 1 in
    3,200). Searcher's 70-digit checks: k3658 to 5e-68 and k203 to
    5e-68, quadratic, points moving about 1e-8 (local families of dimension about 11-12 in the full tableau).
    Near-misses are rarer than at 19 stages (0.24% of starts below 1e-4 vs 1.8%) at a similar success rate.
    The o123333 variant is about 4-5 times as productive per start (3 in 3,292): two more methods,
    `s18_p11_nsgeo_lob18o123333_k1790` (max|a_ij| 19) and `..._k6978` (max|a_ij| 5.4); c_7 is not fixed in that
    variant. Structured family dimension about 5 (67 params, rank 62 at k156, k7321). 70-digit checks: k1790 to
    2.3e-68 and k6978 to 2.1e-68 (quadratic).
24. **Proof analyzer, 2026-12-04 (`analysis/proof/NOTES.md`; lemmas proved on paper, not yet checked
    independently; algebra mod one prime).**
    - **Butcher (1985) covers every weight n** (read, pp. 521-523: stated for 10+n stages, order 8+n, with
      n symbolic), so Sp_n(8,10) = ∅ for all n >= 0. With Lemma 1, Sp_n(9,12) = ∅ for all n gives
      s >= p+4 for every p >= 9.
    - **(5,5) weight lists for symbolic ν:** (1-t)^ν W_1 has no admissible weight and (1-t)^ν W_2 exactly
      five, for every ν > -1 (exact sympy given FINDINGS 21). Hence every irreducible point of Sp_n(6,7)
      satisfies D(1) (Butcher's Lemma 12 for all n).
    - New lemmas: **Lemma Red** (if the vectors P(wc) do not span, a stage can be deleted, so tableaux may be
      assumed irreducible; spine analogue of Butcher's Lemma 5) and **Lemma Rank** (dim of the defect space
      <= j + e - dim R, with e from the weight-free moment classification; keeps joint information on one
      tableau).
    - **(A') status (mod p, updated):** n = 1: generic branch and γ2 empty; β2 ⊂ γ1 (proved); β1 (a_98 != 0) and
      the three γ1 swap sub-cases (c_8 = 1; c_8 != c_9; c_8 = c_9) out of memory at 24 GB in every formulation
      tried, including Krylov coordinates. n = 2: same. Hand derivation (NOTES Sec. 9, proved; one step uses
      γ2 = ∅ mod p): every point of β1 ∪ γ1 has c_5 = 0 or c_4 = c_5. One system (γ1c(i)) is rerunning at 150 GB
      (12 h, started 13:37, CPU 0, `~/rk_proof/ms/g150/`).
      n = 2: generic branch (split by the ν = 2 weights) and γ2 empty; β1, β2, γ1 out of memory.
    - **Independent check (2026-12-04, `analysis/proof/CHECK_RED_RANK.md`): no errors** in Lemma Red, Lemma
      Rank (statement and proof; text corrections: injectivity is used only in Note (b); Note (c) overstates
      the k = 1 case, since Lemma Rank needs p-1 >= s-2 and irreducibility; e = 1 should read e <= 1), Butcher
      1985 for every integer n >= 0 (read pp. 521-540; integrality of n is used on p. 530, so not for real ν),
      or the symbolic-ν weight list. Side result: the (5,5) zero pattern {1,2,3} is nonempty (exact witness:
      leading block of the (6,6) witness with weights A^T b), which does not affect the weight lists.
    - **Irreducible 3-stage blocks at order 4 and 4-stage blocks at order 5 carry no weights** (W(A) = 0:
      (4,3) exact (sympy), (5,4) mod p; controls: (4,4) nonempty), so Lemma Rank with k = 3 applies: in (A')
      the 11 length-<=3 defect vectors span at most 3 dimensions; on the (B) generic branch 10 vectors span
      at most 2. (`analysis/proof/gen_W_irred.py`, NOTES Sec. 2c.)
    - **Lemma W [proved; checked by the manager]: for every irreducible r-stage tableau and every q >= r+1,
      W_q(A) = 0** (no nonzero weight vector, whatever its moments). Induction on r: for u in W_{r+1}, A^T u
      and (c_r I - C) u vanish at stage r and lie in W_r of the leading block, so they vanish; then u is
      supported where c_i = c_r, the words A C^{k-2} force m_k = 0 (k = 2..r) and m_1 = 0, and irreducibility
      gives Pu = 0. Consequence: wherever Lemma Rank lands at (p-k, s-j) with p-k >= s-j+1, e = dim of the
      kernel of the moment map on R, with no classification needed; for every n, the defect vectors of
      length <= 3 span at most 3 dimensions at the top levels of (A) and (B) (k = 3, j = 7), at most 4 with
      k = 4, j = 8 for (B), at most 2 on Γ_n(α), at most 3 in (A'). No mod-p input.
    - (B_n) plan via Lemma Rank at (6,6) needs the (6,6) classification finished (pattern {3,4,5} and the
      four-zero patterns undecided). (A_n) needs a weight-free (6,7) moment classification.
26. **No (11,17) method in the first 17-stage screen** (2026-12-04): six Lobatto designs built on the
    18-stage mechanism (split pairs at stage order 4; 5-stage or 6-stage openings; three or four split
    pairs), 1000 starts each, fast driver: 0 successes in 6000 starts, best residual per design 1.3e-3 to
    2.7e-3. `designs_hi.py` sections (i), (j); `~/rk_search/p11/o17_screen/`. Section (k) (keeping the order-4
    opening stage, dropping an order-3 one): 0 in 3000, best 5.8e-4. The polynomial-prefix diagnostic does not
    separate designs (all reach a continuous order-5 prefix at length 9). Counting: the 18-stage structured
    family has about 62 independent equations on 67 parameters; the 17-stage layouts have 54-60 parameters, so
    they are likely overdetermined within this framework. Deleting a nearly unused stage from any 18-stage
    method and re-solving (unstructured LM) stalls at 5e-5 to 2e-3. Section (l) (stage order 3 at triples or
    pairs, free rows): 0 in 5000 starts, no start below 1e-4, including two 18-stage controls, so lowering the
    stage order below 4 at shared nodes costs more conditions than it frees. Remaining ideas: an 8-stage
    continuous order-5 opening (needs Owren & Zennaro 1992), the λ family of quadrature rules. **λ family**
    (interior nodes = roots of P5 + λP4, section (m)): 0 successes at 17 stages for every λ tried (best 4.7e-4);
    the 18-stage control at λ = -0.5 λ_R had near-misses (best 4.7e-6). **Projected deletion paths** from the 7
    stored 18-stage methods (minimize |d_i|^2 over the order-11 family, `search/hi/deletion_path.py`): |d_i|^2
    falls 4-5 orders, then the trust radius collapses while coefficients grow and the null dimension rises
    (approach to a singular stratum, as at (9,13)); six runs still being continued.
27. **(A') = F(n,7,9) is proved for every integer n >= 0, in characteristic 0** (2026-12-04): in every
    point of Sp_n(7,9), c_9 = 1. Proof proposed by a ChatGPT review (`cgpt/right-cut-proof.md`; the manager
    verified its resultants exactly), checked step by step by the proof analyzer (`analysis/proof/NOTES.md`
    Sec. 10); independent check pending. Idea: a RIGHT cut (right words of length <= 2 vanishing on stages
    2-5, giving a polynomial h != 0) at the same interface as the left cut; the left block forces
    h ∈ {t^2, t^3, t(t-x)(t-x/2)}; the tail forces Cv = c_6 v; the quadrature identity then needs two Gauss
    nodes of t(1-t)^n in ratio 2:1, excluded since Res_x(P_n(x), 8P_n(x/2)) = 13824(n+5)^3(n+6)^2(n+7)
    (17n^3-56n^2-619n-942) has no root at a nonnegative integer. Uses Lemmas 1, Red, Rank, W, Sec. 8 at
    r = 5 and Butcher 1965 (Sp_n(7,8) = ∅). Replaces all the out-of-memory msolve branches (the 150 GB run was
    stopped at 41.5 GB). **Independent check: correct, no errors** (`analysis/proof/CHECK_RIGHTCUT.md`; every step
    re-derived and checked in sympy with n symbolic; 74 numerical Sp_n(7,9) points consistent). Two corrections:
    the claim "for every real n >= 0 except n ≈ 8.408" is unsupported (Butcher 1965's Sp_n(7,8) = ∅ is for integer
    n), and Lemma W bounds P W_4, not W_4. Remark: at n* ≈ 8.408 the last step genuinely fails; the polynomial
    17n^3-56n^2-619n-942 equals g(n-1) for Butcher's p. 530 polynomial g, so the proof repeats Butcher's 1985
    case-0 argument one level down. Next: the analogue for (A) = F(n+1,8,11) and (B).
28. **(B) = F(n,9,12) is proved for every integer n >= 0, in characteristic 0** (2026-12-04): every point of
    Sp_n(9,12) has c_12 = 1. Proof proposed by a ChatGPT review (`cgpt/right-cut-proof-B.md`), independently
    checked (`analysis/proof/CHECK_B.md`): correct after adding one sentence (the singleton moment supports {1}
    and {5} are excluded by positivity, so the six-stage left weight has support exactly {1,2} or {1,5}).
    Mechanism: a left cut after stage 6 gives a nonzero weight (1-t)^n q, deg q <= 3, on the leading six stages
    (ρ(K) = 0 would give dim D_3 <= 2 and contradict irreducibility); the matching right cut leaves two
    adjacent monomials (E = span{t^3,t^4} or span{t^2,t^3}), so one more stage can be killed; on the remaining
    five stages the tail relations give c_12 = 1 (if H_4 = 0) or contradictory values θ_1 = 0 = θ_0 + 1.
    Uses Lemmas 0, 1, Red, Rank, W, Sec. 8 item 5 at r = 6 (weight-free), and Butcher 1985 (Sp_{n+1}(8,10) = ∅,
    integer n). The manager checked the H_j closed form and L(t J^3 h) = H_3 - (n+1) H_4. Tested on the two (6,6)
    witnesses (dim P W_5 = 2, the E table attained) and 13-stage order-9 methods.
    **Consequence: Sp_n(9,12) = ∅ now depends only on (A_n) = F(n+1,8,11)** (with Butcher's Lemma 6 and
    Butcher 1985). Proved toward (A): on any counterexample, dim D_2 = 2 exactly.
    **Hand analyzer (`analysis/proof/HAND.md` Secs. 1-3; independently checked, `CHECK_HAND.md`, no errors, two small
    fixes requested):** at an irreducible point of Sp_n(9,12) with b_12 != 0, c_12 = 1 and either c_11 = 1 or D(1)_n
    holds on stages 2..12; c_11 = c_12 = 1 gives a point of Sp_{n+1}(8,10) = ∅. So **Sp_n(9,12) = ∅ reduces to the
    D(1) sub-case** (HAND.md Sec. 4). **Correction (HAND.md Sec. 5, proved; checked):** that sub-case is
    (A) itself for generic points (independently checked, CHECK_HAND.md; one imprecision fixed: at stages with c_i = 1
    the free b_i must be chosen so that b_12 != 0): under D(1), the point exists iff u = A^T b ∈ Sp_{n+1}(8,11) (with b^T c fixed),
    and conversely any u ∈ Sp_{n+1}(8,11) with c_i != 1 where u_i != 0 extends to such a point (checked exactly on
    random rational points at small (p,s)). So Sp_n(9,12) = ∅ is equivalent to (A) = F(n+1,8,11) restricted to
    counterexamples with c_11 != 1, u_i = 0 where c_i = 1, b_12 != 0; the reduction gives no extra leverage.
    Proved: any point of Sp_n(9,12) would have c_12 = 1, c_11 != 1, and D(1)_n on stages 2..12. Orbit lemma [proved]: on an
    irreducible tableau no nonzero A^T-, C-invariant subspace on stages 2..s is orthogonal to c, so the defect
    orbit gains a dimension per letter. In the open sub-case (c_12 = 1, D(1)_n on stages 2..12, c_11 != 1) the
    tail alone cannot give a contradiction: proof analyzer 2 found a real solution of the relaxed D(1) tail
    system (last five stages of `s13_p9_hpproj_khashin_j1`), so the missing information must come from the left
    side (target: dim D_3 >= 3 for D_3 = span{δ1, A^T δ1, C δ1, ζ}).
29. **(A) = F(m,8,11) proved for every integer m >= 0 (first for 0 <= m <= 12, then symbolically; see below), hence NO explicit RK method of order 9 with 12 stages:
    s_min(9) = 13** (2026-12-04; computer-assisted). Proof proposed by a ChatGPT review
    (`cgpt/right-cut-proof-A.md`); independently checked, no errors or gaps (`analysis/proof/CHECK_A.md`). Secs.
    1-3 hold for every integer n >= 0: a right combination (words <= 2) vanishing through stage 6 has zero exact
    polynomial; a left row and a right combination overlap only on stages 6-7, and tJ - Jt = J^2 gives c_6 = c_7;
    everything reduces to 3 moment families x 4 tail alternatives in two unknowns (x, y). Sec. 4 eliminates
    these exactly over Q: at n = 1 in the note (all 12 Gröbner bases {1}; rerun by the manager,
    `analysis/proof/check/rightcut_A_groebner.py`), and for every n = 0..12 in the checker's independent rebuild
    (`check/check_A.py`). Works over C; integrality of n enters only through Butcher 1985. With (B) (FINDINGS 28),
    Sp_n(9,12) = ∅ for 0 <= n <= 11, so s >= p+4 for 9 <= p <= 20. **All n (proof analyzer 2, second independent
    check of Secs. 1-3; NOTES Sec. 13):** the Sec. 4 elimination with m symbolic (lex Gröbner basis over Q[y,x,ν])
    gives, for each of the 12 systems, an eliminant in ν whose factors are ν+k (k >= 1), 17ν^3-56ν^2-619ν-942
    (root 8.408), Butcher's g(ν) (root 7.408), 1019ν^3+1387ν^2-13031ν-25663 (positive root 3.78), and a degree-10
    polynomial with all coefficients positive: none vanishes at a nonnegative integer. The manager reran all 12
    eliminations (`analysis/proof/pa2/symA.py`, identical eliminants) and confirmed the degree-10 factor's signs.
    **Hence Sp_n(9,12) = ∅ for every integer n >= 0 and s >= p+4 for every p >= 9.** **Independent reimplementation
    (checker, `analysis/proof/check/check_A_sym.py`, CHECK_A.md Addendum):** own encoding (p solved exactly from
    the moments, explicit c_8 in row 1 and a minors variant, no nu-only factors stripped): same 12 eliminants up to
    factors nu+k (k >= 1); it also checked that pa2's stripping of nu-only factors drops only nu+4..nu+8 and leaves
    no equation constant, and rechecked the final step Sp_n(9,12) = ∅ => s >= p+4. `stage_bounds.md` updated.
30. **An EXACT explicit RK method of order 11 with 18 stages (certified)** (2026-12-04, certifier18,
    `analysis/certify18/`). Exact tableau over K = Q(g), g = s+2t (Lobatto-7 node field, degree 8, minimal polynomial
    x^8 - 100/11 x^6 + 830/33 x^4 - 81500/3993 x^2 + 30625/131769), on the main 18-stage design near k156, rational
    parameters c2 = 11/30, c3 = 28/75, c4 = 14/25, c5 = 18/25, b10 = 3/8, b14 = 3/26; max|a_ij| 5.2954, nodes in
    [0, 1]. Proof: `verify18.py` (exact arithmetic in Q[x]/(m), real root isolated in a rational interval; all 3047
    conditions exact) and the manager's independent `analysis/certify18/manager_check/verify_mgr.py` (separate tree
    generator and evaluator; same verdict: 3047 trees, 0 violations; sign change of m on the interval checked).
    Negative control: perturbing one entry gives 3046 violations. Construction: continuation to rational parameters,
    4000-digit refinement, LLL recognition of 35 entries in K, exact linear solve of the remaining 120. Structure:
    family dimension 5; c3 = 2c4/3 forced; c7 = 0.3477650747816... constant on the family (recognized quartic
    181566x^4 - 253044x^3 + 114996x^2 - 17574x + 191, not checked exactly). **Order-11 upper bound: 18 (certified).**
    Stored: `search/solutions/s18_p11_exact_lob18_k156A.txt` (60 digits).
31. **External: D. K. Zhang's public repository `dzhang314/RKResearch` claims stronger results (2026-12-04; found by
    the Lean formalizer, statements read by the manager via the GitHub API; nothing cloned, built or checked here).**
    AI-generated ("agent-reviewed"), not peer reviewed; Lean 4.36.0, Mathlib fc4f59e (our toolchain).
    (a) Palomar entry PALOMAR-2026-12-04-000027, `ai-generated/palomar/erk11` (Challenge.lean / Solution.lean;
    standard axioms; checked by Palomar's comparator): `erk_order_eleven_lower` (real explicit tableau with all
    rooted-tree conditions through order 11 => s >= 17) and `erk_order_eleven_attained` (a 17-stage real tableau of
    order exactly 11). The statement in Challenge.lean uses ordinary tree conditions gamma(t) b^T Phi(t) = 1 and a strictly
    lower-triangular A; it reads correctly to the manager. If valid: s_min(11) = 17, superseding our 15 <= s_min(11) <= 18.
    (b) `RKCert.Paired.explicit_order_nine_at_least_thirteen` (ordered fields, Lean, standard axioms, no sorry):
    s_min(9) >= 13, our main order-9 result, already formalized by a different proof. Their characteristic-0 (unordered)
    column gives only 12 at order 9.
    (c) Their table `ai-generated/lower-bounds/README.md` (ordered fields): order 10 >= 15 (written proof with exact
    certificates, "not yet a single Lean theorem"; with Stepanov's 15 => s_min(10) = 15), 12 >= 19, 13 >= 20, 14 >= 21,
    16 >= 26, ..., 20 >= 32; and a written claim that effective order r >= 11 needs >= ceil(3r/2) stages. These exceed
    our p+4 for every p >= 10 they list. Consequences if valid: no (10,14) method; our 17-stage order-11 search would
    reproduce their witness; our general p+4 theorem is superseded for p >= 10 (it keeps p = 9 and, possibly,
    characteristic-0 fields, if our proof and Butcher 1985 do not use ordering: unchecked).
    **Build check (Lean formalizer, 2026-12-04, `lean/ZHANG_CHECK.md`; clone at d325941 on the workstation):** erk11
    Challenge/Solution build; statements identical under pp.all; `erk_order_eleven_lower` and `..._attained` use only
    propext, Classical.choice, Quot.sound; no native_decide/axiom/extern/implemented_by in the package. Order 9:
    `RKCert.Paired.explicit_order_nine_at_least_thirteen` (ordered fields, StrictLower, all tree conditions through 9 =>
    13 <= s) builds with the standard axioms only. Palomar's comparator (`lake comparator --inadvisably-no-sandbox`, user
    approved, 2026-12-04; 11.4 min, 3.2 GB): "Lean default kernel accepts the solution. Your solution is okay!";
    leanchecker replay crashed (segfault, 61 min), rerun
    PID 3718991. Their 17-stage witness: residual 1.5e-31 at 40 digits over 3047 trees (rkfast);
    `search/solutions/s17_p11_zhang_rkresearch.txt`.
    **Note (2026-12-04, later):** the 18-stage long run `o18_long2` was stopped by the user's request after about 8 h
    (37,016 starts on the main and variant designs); 4 more numerical (11,18) methods (k3460, k4251, k8477 on o123333;
    k24598 on o123334; solver residuals 3.5e-10 to 9.1e-10, not refined) stored in `search/solutions/`, 11 in all.
32. **The lower-bound proof holds over every field of characteristic 0 (char-0 agent, 2026-12-04; INDEPENDENTLY
    CONFIRMED by the char-0 checker, `analysis/char0/CHECK_CHAR0.md`, own scan done before reading the audit, own
    script `check_char0_indep.py`; minor corrections: the D resultant has no (m+1)^3 factor in lowest terms; one more use
    of injectivity in Sec. 13 Step 2, covered by Hk(1,3;m) != 0; Butcher 1965 Lemma 13 is only on the (A') path; the
    r = 5 cut-relation classification should be written out in NOTES Sec. 8 (re-derived by hand over K by the checker);
    extra check: Butcher 1985's division Q/P is legitimate).** `analysis/char0/CHAR0.md`,
    `char0_checks.py` (manager reran it: identical output, 35 s). All positivity/conjugation steps in (B), (A), (A')
    and the final step reduce to nonzero fixed rational Gram (Hankel) determinants of t^a(1-t)^m dt (closed forms:
    positive constant over products of (m+k), k >= 1). The one step that used reality (NOTES Sec. 13 Step 2, case
    a_76 = 0, cubic h: real node, Jh >= 0) is replaced by exact resultants with m symbolic (e.g.
    Res(P_{m+1}, L(J^3 h)) = 576(m+3)^2(m+4)(m+6)(m+7)^2), none vanishing at integers m >= 0. Butcher 1985 and 1965
    (Lemma 13) were read for ordering only: case splits are = 0 / != 0, sign remarks are used only as "nonzero",
    Descartes is applied to g(n) in the integer n; (3.12) and Res_x(p, quintic) re-verified exactly. **Consequence:
    no 12-stage order-9 explicit RK method over C (any char-0 field), and s >= p+4 for p >= 9 in characteristic 0.**
    Zhang's table gives only 12 at order 9 in characteristic 0 (no counterexample, only a missing proof); so the
    order-9 entry in characteristic 0 would be new. NOTES Secs. 10, 13 still need the wording change (conjugation
    sentences -> algebraic forms).
33. **Comparison with Zhang's RKResearch (comparison agent, 2026-12-04; read-only, clone at d325941, upstream README as
    of 2026-12-04; nothing built).** `analysis/compare_zhang/COMPARISON.md`. His order-9 results (Lean, ordered fields)
    and all his written bounds use ALL rooted-tree conditions; nothing on spine-only subsystems. Uniform written bounds
    s >= ceil(3p/2)-1 (p >= 10) and ceil(3p/2) (p >= 11) over all rings: >= p+4 for p >= 10. Shared techniques:
    peeling with (1-t)^n weights, left/right rank counts, tJ - Jt = J^2, c_s = 1 at the boundary; he does not use
    Butcher 1985. His order-9 proof: case split with a degree-48 eliminant and mod-prime checks; Lean closure about
    40-50k lines. Ours: about 370 lines plus a 66-s sympy elimination, not machine-checked. **Not in his work:**
    (i) infeasibility of the spine subsystem at (9,12) for every weight n (by FINDINGS 14, unverified, this would be a
    stage bound for linear non-autonomous ODEs); (ii) s_min(9) = 13 in characteristic 0 (FINDINGS 32); (iii) a much
    shorter proof. Everything for p >= 10, the (11,18) method and the split-pair idea are covered or superseded.
34. **Manuscript: Runge-Kutta order conditions for linear time-dependent problems (manager, 2026-12-04, at the user's
    request).** `writeup/linear_spine/linear_spine.tex` (7 pages): order p on all y' = M(t)y (all dimensions) iff
    phi(kappa) = psi(kappa) for the 2^p - 1 sequences of weight <= p (sufficiency via the Neumann series of the
    matrix-valued K-function and the Dyson series; necessity via an explicit nilpotent system of dimension 2^p); with
    c = Ae these are the 2^{p-1} spine-tree conditions. Butcher 1975 (proof uses only T' = spine trees, Sec. 3, checked)
    and Butcher 1985 (uses only conditions (1.3), b^T Z...Z c, checked) therefore hold for linear time-dependent
    problems: minimal stage counts coincide with the classical ones for p <= 8 (and p = 9 with our result).
    Revised 2026-12-04 (user's suggestion): proof via vanishing elementary differentials of non-spine trees (sufficiency)
    and the HNW II.2 Exercise 4 problem, which is linear time-dependent for spine trees (necessity); 6 pages. Checked
    exactly by `check_spine.py` (counts through p = 10; F(t) = 0 exactly for the 5 non-spine trees with <= 6 vertices;
    the test problem with the method applied directly, 32 spine trees);
    example (`example.py`): observed order 4.98 (linear) vs 4.00 (nonlinear).
    **Correction (manager, 2026-12-04 evening): the identification is known.** Kennedy & Carpenter, NASA/TM-2016-219173,
    Sec. 2.1, eqs. (7)-(9) (read by the manager from the NTRS PDF), following Verner (Appl. Numer. Math. 22 (1996)
    345-357; not read, paywalled), list quadrature, subquadrature and extended subquadrature conditions, the last of the
    form b^T C^{k0-1} A C^{k1-1} ... A C^{k-1} e, as the conditions for y' = A(t)y + f(t), with 2^{p-2} new ones at
    order p (stated, not proved there). So our earlier 'no prior statement found' was wrong. The revised manuscript (new
    title 'How many stages do explicit Runge-Kutta methods need for linear time-dependent systems?', by another agent)
    cites both and centers on the stage-count transfer (Butcher 1975 T' and 1985 eq. (1.3)); reviewed by the manager.
35. **Self-contained proof document (proof writer, 2026-12-04).** `writeup/proof/proof.pdf` (27 pages): s >= p+4 for
    p >= 9 over every field of characteristic 0, spine conditions only (so also for linear time-dependent problems).
    Incorporates the CHECK_CHAR0 corrections; states and proves the r = 5 support classification (Prop. 5.16, missing
    from NOTES Sec. 8); uses the char-0 proof of F(N,6,7), Sp_N(6,6) = ∅ (CHECK_A item 5) instead of the single-prime
    input; one boxed new argument (padding with unused stages). Computer steps C1-C7 rerun. Still to check: the
    general-form restatements of the cut and tail lemmas, its condensed Thm 3.1, Butcher 1985 Table 2.1 and cases 9,
    12, 13, 16, and a human read.
    Revised by another agent to paper style (21 pages; new Gaussian-quadrature + resultant argument for (A) Step 4;
    positivity in a real embedding of Q(x) for Step 2(e)); every step checked by the manager and all computations
    recomputed independently (`writeup/proof/check_proof.py`, 0 failures); notation fixes (c05aadc, 8ea6465).
36. **Zhang's weaker uniform bound s >= ⌈3p/2⌉-2 needs only caterpillar (spine) conditions (Lean supervisor,
    2026-12-05/06; written check, not formalized, not independently verified).** Source: `dzhang314/RKResearch`
    HEAD 3bfc18ab (2026-12-05), `ai-generated/lower-bounds/paid-beta/01-PAID-GRADE-FIVE-SURPLUS.md`, inequality (1):
    for an output row exact for ℓ_m(f) = (1/m!)∫(1-x)^m f on all rooted trees through effective order r >= 5, the last
    nonzero position is >= ⌈3r/2⌉-2 (fields with the needed factorials nonzero). Each step was rebuilt using only words
    in A and C applied to **1** (rooted caterpillars): separation E_k = P_{<=k}(c) ⊕ F_k for 2k <= r (tests b C^a v and
    the moment matrices [(a+i+j)!/(a+b+i+j+1)!], nonsingular by his argument and checked exactly for a <= 3, b <= 7,
    size <= 8, `gram.py`); strict growth dim F_k >= k-1 (d = Ac - c⊙c/2, A F_k + C F_k ⊆ F_{k+1}, and the nilpotent
    D^†A lemma); the reverse rows V_j from h1 = (m+1)bA - bY, h2 = (m+2)bYA - bY^2 (Y = I - C), whose pairings with
    E_q are b·(word)·1 of length <= r-1; the extra column e_s (c_s = 1) in the odd case h1 = 0. Hence, for caterpillar
    order p over char-0 fields, s >= max(p+4, ⌈3p/2⌉-2); the second exceeds p+4 from p = 13 (both 16 at p = 12).
    Zhang's stronger ⌈3p/2⌉-1 (01) and ⌈3p/2⌉ (06/07/08) use the grade-five surplus dim F_5 >= 5, which uses
    d⊙d ∈ F_4 (not a caterpillar), and further files using componentwise products (`erk-dense-width/*`,
    `REVERSE-CLOCK-CHARTS.md`); whether a caterpillar-only replacement exists is open. Consequence: a p+5 caterpillar
    theorem would be new only for p = 10, 11, 12 (ties at 13, 14; weaker from 15).
    Numerical check (`analysis/compare_zhang/caterpillar_ineq1/catsan.py`, scipy TRF, all 2^{p-1} caterpillar
    conditions, workstation): at s = ⌈3p/2⌉-2 residual ~1e-16 (p = 5, 6, 7 with s = 6, 7, 9); one stage fewer, residual
    stalls at 4e-7 to 2.5e-6 with coefficients 42-131 (consistent with no solution; not a proof).
    **Update (2026-12-07):** the open question is answered: a caterpillar-only proof exists for ⌈3p/2⌉-1 (p >= 10, item 37)
    and for ⌈3p/2⌉ (p >= 10, items 41 and 42).

**Items 37-45 (2026-12-07, realization team; plan and results table in `realization/PLAN.md`).** They use only the caterpillar
(spine) conditions, over any field of characteristic 0. Cat(p,s) is the set of explicit s-stage tableaux that satisfy them
through order p. Each result was checked by a separate agent, and the main ones also by the supervisor. Nothing is peer
reviewed, and the proofs in items 37-42 are not formalized in Lean. Zhang's repository (items 31, 33) has priority for the
counting method, and for the nonlinear bounds at orders 9-11 over the reals and ⌈3p/2⌉ at p >= 11, with all rooted trees.

37. **Three-halves bound from caterpillars: s >= ⌈3p/2⌉-2 for p >= 5 and s >= ⌈3p/2⌉-1 for p >= 10.** Also for the weighted
    conditions with (1-t)^m, m >= 0. The second bound needs dim F_5 >= 5 (F_k: combinations of words of length <= k that are zero
    in the exact polynomial model), proved without componentwise products of defects. `cgpt/caterpillar-three-halves-bound.md`,
    `writeup/three_halves/caterpillar_stage_bound.tex`; checked twice (`realization/checks/CHECK_THREE_HALVES.md`,
    `realization/cat10_theory/NOTES.md` Sec. 1). The count alone gives the minimum 6, 7, 9 at orders 5, 6, 7.
38. **Order five: what the diagonal matrix C is used for.** Only to exclude Jordan blocks of C at the nodes 0 and 1. If C may
    be lower triangular, five stages suffice for order 5. `realization/order_five/NOTE.md`; check
    `realization/checks/CHECK_ORDER_FIVE.md`.
39. **Short proof that order 8 needs 11 stages (Butcher 1985).** By hand. More generally, every even order 2q >= 8 needs
    at least 3q-1 stages, for all weights (1-t)^m and without assuming c = A1. Gives s >= p+3 for p >= 8.
    `realization/order8/PROOF.md`; check `realization/checks/order8/CHECK_ORDER8.md`.
40. **Short proof that order 9 needs 13 stages.** By hand; with item 37 it gives s >= p+4 for all p >= 9, without the long
    case analysis and the Gröbner eliminations of items 28 and 29 (which also cover the weighted conditions at (9,12); this
    proof does not). `realization/order9/PROOF.md`; check `realization/checks/order9/CHECK_ORDER9.md`.
41. **Order 10 needs 15 stages, so s_min(10) = 15 (attained by Stepanov's method), over R, C and every field of
    characteristic 0.** First proved with computer algebra (`realization/cat10_theory/NOTES.md`, check
    `realization/checks/cat10/CHECK_CAT10.md`), then by hand (`realization/order10_short/PROOF.md`, check
    `realization/checks/order10_short/CHECK_ORDER10_SHORT.md`). Zhang states 15 over the reals and 14 in characteristic 0.
    Unweighted conditions only. This makes searches at (10,14) (FUTURE_TASKS item 5) pointless.
42. **Order p >= 11 needs at least ⌈3p/2⌉ stages.** By hand, for all weights (1-t)^m and without c = A1. At order 11 this is 17,
    attained by Zhang's 17-stage method. `realization/order11/PROOF.md`; check `realization/checks/order11/CHECK_ORDER11.md`.
    **Consequence of items 37-42:** up to order 11, explicit methods with c = A1 need the same number of stages for
    y' = M(t)y as for nonlinear problems (6, 7, 9, 11, 13, 15, 17 at orders 5-11). Order 12 is open: 18 from caterpillars,
    19 claimed by Zhang for real nonlinear methods (not checked here). **Update:** 19 from caterpillars, item 46.
43. **Document with all these proofs:** `writeup/proof/short_proofs.tex` (15 pages, introduction for non-experts; order 10 over the
    reals only). Checked twice: `realization/checks/order11/CHECK_SHORT_PROOFS.md` and
    `realization/checks/order10_short/CHECK_SHORT_PROOFS_2.md`.
44. **The last arithmetic step of these proofs cannot be avoided.** Over some finite fields tableaux with one stage fewer exist:
    order 8 with 10 stages (weights m = 2, 3, 4; fields with 79, 1613, 23 elements), order 9 with 12 stages (139^2 elements), order 10
    with 14 stages (13, 73, 463, 1231 elements). They satisfy every step of the proofs except the last one. Diagonal C is
    needed too: with Jordan blocks of C at two interior double nodes, all 512 conditions hold numerically at (10,14) (residual
    < 1e-55, `realization/cat10_theory/NOTES.md` Sec. 8). So a numerical search there can show decreasing residuals with
    growing coefficients although no method exists. Tableaux and scripts: `realization/checks/`.
45. **Connections to other problems** (`realization/connections/CONNECTIONS.md`; check `realization/checks/CHECK_CONNECTIONS.md`).
    (a) Continuous explicit methods of order p >= 6 need at least 2p-1 stages, already for y' = M(t)y. The bound 2p-2 is
    essentially known (Carnicer 1991; Verner and Zennaro 1995), and 11 at order 6 is reported there as attained. No published
    2p-1 for p >= 7 was found, but the literature after 1995 was not searched systematically.
    (b) If a stage may use a linear combination of values of M at several times, five matrix-vector products give order 5 for y' = M(t)y, and
    O(p log p) products give order p. So the order-five barrier comes from using M at a single time in each stage.
    (c) No published minimum stage count for y' = M(t)y at order 10 or above was found.
46. **Order 12 needs at least 19 stages (2026-12-07), from the caterpillar conditions, over every field of characteristic 0.** By hand.
    (a) If bA != b(I-C), there are at least 6 independent row defects of length <= 5, so 18 stages force bA = b(I-C).
    (b) In that case c_7 = c_8 = x, and a row on stages 2..8 acts as evaluation at x; x and its counterpart x' from the reversed
    method are zeros of L_6' (interior Lobatto nodes), and int_0^x t L_6'(t)/(t-x') dt = 0, which is false because the integral has 5-adic
    valuation -1. `realization/order12/` (README, NOTES Sec. 2, PROOF_H0); checks `realization/checks/order12/`,
    `realization/checks/order12_h0/`. Zhang states 19 over the reals and 18 in characteristic 0.
47. **Better lower bounds for p >= 14: 22 at order 14, and ⌈3p/2⌉+2 for p >= 15** (25, 26, 28, 29, 31, 32 at orders 15-20), same setting as
    item 46, from further defects of length 6 and 7. The values at odd orders use Lemma E of `realization/checks/order12_h0/CHECK_H0.md`,
    proved by that checker, re-derived by the supervisor and proved again independently in `realization/checks/short_proofs_12/CHECK.md`. At orders 14, 15, 17, 19 they exceed
    Zhang's stated bounds (21, 23, 27, 30); at 16, 18, 20 they equal the real ones stated there. Order 13: item 48.
48. **Order 13 needs at least 21 stages (2026-12-07), from the caterpillar conditions, over every field of characteristic 0.** By hand. 20 stages
    force bA = b(I-C) and the structure of item 46(b) at both ends, with nodes x != 0 and x' != 1. With theta = t(t-x) and sigma = (1-t)(t-x'), there are a row on
    stages 1..12 with weight (sigma^3)'' and a column on stages 11..20 with polynomial (theta^2 T)', T != 0, deg T <= 2. Three vanishing products give
    int_0^1 (sigma theta T)^2 dt = 0, which is impossible over the reals. Over other fields three polynomial equations for x and x' have no
    common solution (13-adic argument by hand; also a Groebner basis over Q). `realization/order13/PROOF.md`, check `realization/checks/order13/`.
    It uses Lemma E (item 47). Zhang states 20. Superseded by item 49.
49. **Lower bound growing like 5p/2 (2026-12-07): at least 5q-11 stages for p = 2q >= 12 and 5q-8 for p = 2q+1 >= 11**, that is
    19, 22, 24, 27, 29, 32, 34, 37, 39 at orders 12-20. From the caterpillar conditions, over every field of characteristic 0, by hand. Let F_k be the columns of
    words of length <= k with polynomial zero. Then dim F_{k+1} >= dim F_k + 2 for 5 <= k <= p-5, and the same for rows. If F_k grew by one dimension only, there would
    be rows ending at four consecutive stages that act on polynomials as the second integral up to a node x, the integral, the value at x and the derivative at x;
    the last two contradict that C is diagonal. `realization/growth/PROOF.md`, independent check `realization/checks/growth/CHECK.md` (no error found).
    It replaces the proofs of items 46-48 and improves their bounds at order 13 and from order 14 on. The bounds exceed all those stated by Zhang for orders 13-20.
    Whether the growth per degree is unbounded: yes, item 50.
50. **The number of stages grows faster than linearly in p (2026-12-07): at least (2/3)(q-3)^{3/2} - q/2 stages, q = floor(p/2) >= 3**, that is about
    0.236 p^{3/2} for large p. From the caterpillar conditions, over every field of characteristic 0, by hand. If delta = dim F_{j+2} - dim F_j and 2(j+2) <= p, then
    j+1 <= delta^2 + 3 delta + 1. The new pivots (first nonzero positions) of E and F between degrees j and j+2 cut the stages into at most 2 delta + 3 blocks. On a block, modulo columns with
    polynomial zero, CA - AC = A^2 with C diagonalizable and A nilpotent, so A^2 = 0 there. Since integration is injective on polynomials, a block has room for few of the j+1 independent polynomials.
    `realization/superlinear/PROOF.md`, independent check `realization/checks/superlinear/CHECK.md` (no error found; the check also improved the constant). With item 49 the bounds improve from p = 62 on
    (267 instead of 239 at p = 100, 7487 instead of 2489 at p = 1000). The rate is exactly p^{3/2}, for linear problems by item 52 and for nonlinear problems by item 54. **Priority:** M. Moenius published a p^{3/2} lower bound with the same leading constant one day earlier (item 54). Not peer reviewed, not in Lean.
51. **Better bounds from order 32 on (2026-12-07):** 70, 74, 76, 79, 82, 86, 88, 91, 94 stages at orders 32-40, and 127, 164, 238, 326 at orders 50, 60, 80, 100. With F_k as in item 49,
    dim F_{k+2} >= dim F_k + 5 for 14 <= k <= p-14, and dim F_{k+1} >= dim F_k + 3 for 29 <= k <= p-29. Long case analysis by hand; the bounds from order 46 on and the second statement also use a computed count (two programs agree).
    `realization/superlinear/step_two/NOTES.md`, independent check `realization/checks/step_two/CHECK.md` (no error found; the check also sharpened one lemma). Nothing changes up to order 31. Not peer reviewed, not in Lean.
52. **For linear problems y' = M(t)y the number of stages grows like p^{3/2}, not p^2 (2026-12-07).** For p = M(M+1)/2 + 1 there is an explicit method with 1 + M(M+1)(4M-1)/6 stages and distinct nodes
    that satisfies all caterpillar conditions of order p: about 1.886 p^{3/2} stages. With item 50 the least number S(p) satisfies 0.236 p^{3/2} - O(p) <= S(p) <= 1.886 p^{3/2} + O(p). Idea: a stage with a new node can realize a functional nu of order j if nu(J.) and nu((t-x).)
    are available with order j-1; one functional of order e+h has (h-a+1)(h-a+2)/2 independent successors nu J^l q(t) of order e+a, so about 4e stages raise the degree e by about sqrt(2e). `realization/quadratic/lower/NOTES.md`; independent check with its own implementation in
    `realization/checks/quadratic/` (all 2047 conditions of order 11 with 51 stages modulo a prime; orders 4 and 7 over Q; numerical order on a noncommuting linear system). Fewer stages than Euler extrapolation from p = 7 on (with the mixed steps of the notes) and than He and Huang's stated count from p = 52 on. The tested examples have nonlinear order 4 only, and large coefficients.
    Consequence: caterpillar conditions alone cannot give a lower bound better than const*p^{3/2}. Not peer reviewed, not in Lean; the literature was not searched for this result.
53. **Fewer stages for linear problems (2026-12-07): about (2/3) p^{3/2}, and 24, 32, 41, 61, 118, 184, 338 stages at orders 12, 14, 16, 20, 30, 40, 60.** (a) Overlapping the steps of item 52 gives systems with unique polynomials up to degree k and about 0.943 k^{3/2} stages.
    (b) *Joining:* a system with unique polynomials up to degree e and the reflection of one for degree e' give a method of caterpillar order e+e'+2 whose number of stages is the sum. So for even p the least number of stages for linear problems is determined, up to an error of at most p/2, by the smallest dim E_k near k = p/2.
    All methods of the table were built exactly modulo a prime and lift to the reals. A numerical 22-stage method of linear order 12 (coefficients up to 54) comes from Zhang's order-11 method. The constant 2/3 holds for ordinary tableaux (`realization/quadratic/construct/ORDINARY.md`, checked).
    `realization/quadratic/construct/NOTES.md`, independent check `realization/checks/quadratic_construct/CHECK.md`. Linear problems only; not peer reviewed, not in Lean.
54. **External result: the minimal number of stages for nonlinear problems grows like p^{3/2}** (M. Moenius, Zenodo, doi:10.5281/zenodo.24887326, published 2026-12-06; proofs by AI agents, not peer reviewed; a Lean proof is claimed for part of it, not public).
    Lower bound (2/3)q^{3/2} - (3/2)p, q = floor(p/2), and constructions of classical order p with at most 201 p^{3/2} stages, and (4/3)p^{3/2} + O(p^{5/4}). Idea of the upper bound: the correction of a dense approximation of order k is a linear problem up to order about 2k.
    Checked here: all main theorems rederived and both constructions implemented independently, with all tree conditions up to order 13, no error found (`realization/checks/moenius/CHECK.md`). Comparison with items 49-53: `realization/nonlinear/COMPARISON.md`. Our bounds are larger at every order compared (267 against 134 at p = 100).
55. **Nonlinear problems: at most (2/3) p^{3/2} + 4p stages for every order p >= 3 (2026-12-08)**, with rational coefficients; half the leading constant 4/3 of item 54, and the same constant as for linear problems (item 53). So 0.236 p^{3/2} - O(p) <= a(p) <= 0.667 p^{3/2} + O(p).
    It combines Moenius's linearization and endpoint correction with the pipeline of item 53. New: in a step from dense order q to 2q+2 the orders up to q need not be built again. `realization/nonlinear/PROOF.md`, independent check with its own implementation in `realization/checks/nonlinear/`
    (all rooted trees up to order 13 modulo a prime, up to order 11 over Q). The coefficients are large and not optimized. Not peer reviewed, not in Lean.
56. **Constructed nonlinear methods at moderate orders (2026-12-08):** exact rational methods of orders 10-14 with 17, 20, 22, 26, 29 stages (`realization/nonlinear/build/methods/`; all rooted trees checked by two programs), and methods built modulo a prime for every order up to 100, for example 37, 55, 111, 180, 769 stages at
    p = 16, 20, 30, 40, 100 (order tested with power series by two programs; for p >= 15 not certified in characteristic 0). Fewer than He and Huang's (p^2-2p+8)/4 from p = 8 on. **But D. K. Zhang states explicit methods with fewer stages up to order 20** (20, 23, 26, 31, 34, 38, 42, 46, 51 at p = 12-20; not checked here),
    and for p <= 11 known methods are better. `realization/nonlinear/build/NOTES.md`.
    *Improved by one stage* at p = 8, 10, 11 (11, 16, 19 stages, rational, stored in `methods/`) and, modulo a prime, at p = 20, 21, 24, 25, 28-31 (54, 60, 75, 81, 98, 105, 110, 118): the node of the last stage(s) is chosen from the remaining moment equation, instead of prescribed (note in `cgpt/`, `lower-bound-slack-constructions.md`).
    The supervisor checked the three rational methods on all rooted trees over Q, and p = 20, 21, 24, 30 with the independent series test. The same note lowers the general count of item 55 to (2/3)p^{3/2} + 3p + O(sqrt p), since auxiliary stages are needed at triangular degrees only (argument read by the supervisor, counts recomputed: 896 instead of 932 stages at p = 100).
57. **SDIRK methods: p^2/8 is the right leading term (2026-12-08).** For every rational gamma != 0 and every p >= 3 there is a rational SDIRK method (all diagonal entries gamma) of classical order p with at most p^2/8 + 15p/8 stages. The lower bound p(p+2)/8 for methods without zeros on the diagonal,
    already for linear problems, is D. K. Zhang's (CA - AC - A^2 has the diagonal entries -a_ii^2); extrapolation of the implicit midpoint rule attains it at every even order. So SDIRK methods need order p^2 stages, while explicit and general DIRK methods need order p^{3/2}: DIRK methods with few stages must have many explicit stages.
    `realization/dirk/upper/NOTES.md`, independent check with a shorter proof and its own implementation in `realization/checks/dirk_upper/CHECK.md` (all rooted trees for p <= 11 modulo a prime, p <= 10 over Q). Constructed SDIRK methods for linear problems have 17, 23, 30, 38, 48, 58 stages at p = 10, 12, ..., 20 (over a number field; real nodes not proved).
    Our nonlinear SDIRK and DIRK methods at p <= 20 have more stages than those stated by Zhang. Not peer reviewed, not in Lean.
58. **DIRK methods (A lower triangular, any diagonal): at least 5q-15 stages for p = 2q >= 12 and 5q-12 for p = 2q+1 >= 13 (2026-12-08)**, that is 15, 18, 20, 23, 25, 28, 30, 33, 35 at p = 12, ..., 20, from the caterpillar conditions, over every field of characteristic 0. By hand.
    At p = 12 and 13 the numbers are Zhang's, and equal to the stage counts of methods stated by Zhang. At p = 14 to 20 they are larger than Zhang's lower bounds in characteristic 0 (19, 21, 22, 24, 25, 27, 29; at p = 14 Zhang has 20 over the reals). Zhang's methods there have 21, 24, 27, 30, 34, 38, 42 stages.
    So if those methods are right, the minimum is 20 or 21 at order 14 and 23 or 24 at order 15. The count is four stages less than for explicit methods (item 49). The lower bound of order p^{3/2} (item 50), with the same leading constant, also holds for DIRK methods.
    Written up in `writeup/proof/dirk_bounds.tex` (checked in `realization/checks/dirk_note/`). `realization/dirk/lower/NOTES.md`; independent check in `realization/checks/dirk_lower/CHECK.md`, with the exclusions confirmed by Groebner bases over Q (Singular). Zhang's methods of orders 12 (modulo primes) and 13 (numerically) have exactly the dimensions that equality requires.
    The supervisor repeated this at order 12 with separate code, and found that the reduction of that 15-stage method modulo one prime satisfies all 7813 order conditions through order 12 (`supervisor_zhang12.py`); this is evidence for the method, not a proof in characteristic 0. Not peer reviewed, not in Lean.
59. **A DIRK method of order 19 with 37 stages (2026-12-08, numerical)**, one stage fewer than the best one stated by Zhang (38); the lower bound is 33 (item 58). Real coefficients to 65 digits in `realization/moderate/dirk/methods/order19_37.txt`, up to 9e4 in size; 29 of the 37 stages are implicit.
    It joins Zhang's 15-stage end block to a new 22-stage first block that starts from Zhang's 11-stage method of order 10. Power-series tests with two programs (`realization/moderate/dirk/check_file.py`, `realization/checks/moderate_dirk/series_test.py`) on five random nonlinear systems in all: relative defects
    at most 2e-41 through order 19, and order 20 fails; all rooted trees through order 12 hold numerically. That an exact method exists nearby is not proved (`FUTURE_TASKS.md`, item 8b). Also rebuilt there: Zhang's real 11-stage DIRK method of order 10 (all 1205 trees hold numerically), which attains the lower bound 11.
60. **Linear problems y' = M(t)y: order 13 needs exactly 22 stages, and order 14 needs 24 or 25 (2026-12-08).** Explicit real methods with 22 stages (order 13) and 25 stages (order 14) exist: proved by hand and with interval arithmetic. The lower bounds 22 and 24 are item 49. Coefficients up to 231 and 1.8e10.
    The tool is a splitting criterion (Theorem J): given first and last stages without common nodes extend to a method of order p for linear problems if and only if two families of polynomials are orthogonal. This leaves 7 and 6 equations, if the two halves are reflections of each other.
    `realization/one_more/pattern/NOTES.md`; independent check, with a simplified theorem, its own certificates and negative controls, in `realization/checks/one_more_pattern/CHECK.md`. The supervisor reran the certificates and tested the tableaux with a third program. **For nonlinear problems both methods have order 6 only**, so items on nonlinear stage counts are not affected. Open: order 14 with 24 stages. Not peer reviewed, not in Lean.
61. **Explicit methods with nonnegative coefficients (2026-12-08): structure, and the positivity step-size coefficient gamma** of Fekete, Ketcheson and Loczi (J. Sci. Comput. 74 (2018) 244-266).
    (a) gamma > 0 implies order p <= 5, and it does occur at order 5: a rational 7-stage method with distinct nodes has 0.385 < gamma < 0.495 (`realization/checks/nonneg_construct/nonconfluent.txt`; not optimized). For any explicit method in which all stages influence the result, gamma > 0 if and only if A, b >= 0 and the zero pattern satisfies a simple condition on paths of three steps. No explicit method of order 6 or higher preserves positivity for all problems of that paper under a positive step-size restriction of its form.
    (b) Order 5 with A, b >= 0 needs exactly 7 stages (7-stage methods were known). Order 6 needs at least 8, and order p >= 7 at least 2p-4. A stage at distance l from the output has order at least floor((p-1-l)/2).
    (c) For large p the minimum number of stages with A, b >= 0 grows like p^3 log p (lower and upper bounds of this size), much faster than p^{3/2} without sign restrictions.
    `realization/nonneg/structure/NOTES.md`; independent check in `realization/checks/nonneg_structure/CHECK.md` (the exclusion of six stages was repeated with exact elimination and the solver z3; the supervisor reran it). The exclusion of six stages is not in Ruuth and Spiteri, J. Sci. Comput. 17 (2002) 211-220, nor in their paper in SIAM J. Numer. Anal. 42 (2004) 974-996 (both read); a short web search found no other source. The former uses the order-5 condition b(Ac - c^2/2)^2 = 0, which is the first case of the argument behind the distance statement in (b). Not peer reviewed, not in Lean.
62. **Constructed explicit methods with nonnegative coefficients (2026-12-08): 7, 10, 14, 20, 32 stages at orders 5, 6, 7, 8, 9** (`realization/nonneg/construct/methods/`). Order 5 has rational coefficients, with nodes 0, 1/5, 1/4, 2/5, 3/5, 4/5, 9/10. At orders 6 to 9 an exact-arithmetic contraction argument proves that an exact nonnegative method lies within 1e-40 of the stored numbers.
    The lower bounds are 7, 8, 10, 12, 14 (item 61). Order 6 probably needs 10 stages: 47,300 starts with 9 stages, over all admissible layer vectors, found nothing. General upper bound: (2/3)p^3 log p + O(p^3) stages (an explicit sum, Theorem 2' of the notes; the sharper form is from a note in `cgpt/`, `new-results-dec08.md`), so the growth p^3 log p of item 61 is sharp.
    `realization/nonneg/construct/NOTES.md`; independent check in `realization/checks/nonneg_construct/CHECK.md` (certificates at orders 6 to 8 repeated with other code; order 9 not repeated). The supervisor tested all stored methods on all rooted trees with separate code, and recomputed the bounds for gamma at order 5 with a second program. Not peer reviewed, not in Lean.
63. **Linear problems y' = M(t)y: order 12 needs exactly 19 stages (2026-12-08).** Explicit real methods with 19 stages exist (proved by hand and with interval arithmetic); the lower bound is item 49. With item 60 the bounds of item 49 are attained for linear problems at orders 12 and 13.
    The construction keeps the dimensions that 19 stages force, which leaves three equations in three unknowns; two real zeros are known, each with a 10-parameter family of methods. Example: `realization/one_more/order12/methods/cat_s19_p12.txt`, coefficients up to 3.8e3. It does not have order 12 for nonlinear problems.
    `realization/one_more/order12/NOTES.md`; independent check with a shorter proof, its own certificates for both zeros and negative controls in `realization/checks/one_more_order12/CHECK.md`. The supervisor tested three tableaux with a third program.
    *Nonlinear problems with 19 stages: open* (Zhang states 20). Proved necessary conditions: with F_k as in item 49 and E_6 the span of the columns of words of length <= 6, sum_i b_i y_i x_i = 0 for y in F_5 and x in E_6, and F_5, F_6 are closed under componentwise products of total degree at most 5 and 6. The numerical searches so far are not evidence either way. Not peer reviewed, not in Lean.
64. **A DIRK method of order 20 with 41 stages (2026-12-08, numerical)**, one stage fewer than the best one stated by Zhang (42); the lower bound is 35 (item 58). `realization/moderate/dirk2/methods/order20_41.txt`, 65 digits, coefficients up to 89 in size, 31 implicit stages.
    Also order 19 with 37 stages and coefficients up to 35 (`order19_37b.txt`) instead of 9e4 (item 59). Tests from the files: all rooted trees (20,247,374 through order 20, defects at most 6.4e-24; 7,421,146 through order 19, at most 4.8e-39), and power series on random nonlinear systems with two programs (defects at most 1e-50); order p+1 fails in both cases.
    The construction joins Zhang's 18-stage end block to a 22-stage first block and one more stage. That exact methods exist nearby is not proved (`FUTURE_TASKS.md`, item 8b). No stage count was lowered at orders 14 to 18; `realization/moderate/dirk2/NOTES.md`, Section 4, says which constructions cannot work there (arguments not checked independently).
    *Stability:* these methods are stage-count records, not stiff integrators. The three stored methods of orders 19, 19b and 20 have 5, 6 and 10 negative diagonal entries, and their stability functions have poles on the negative real axis, the closest at about -8.95, -3.09 and -7.17 (note in `cgpt/`, `all-cuts-and-lobatto.md`; script rerun by the supervisor).
65. **DIRK methods, linear problems y' = M(t)y: order 14 needs exactly 20 stages over the reals (2026-12-08).** A real 20-stage method exists (proved by hand and with interval arithmetic); the lower bound is item 58. Decimal version in `realization/dirk/order14/methods/lin14_s20.txt`, coefficients up to 5.0e4, eight explicit stages, three negative diagonal entries.
    The method is joined from two halves with ten stages: 8 equations for 14 parameters. It has classical order 6 only, so **for nonlinear problems it is still open whether 20 or 21 stages are needed** (Zhang states 21).
    Also proved: equality at every cut, as for explicit methods (`realization/one_more/LEADS.md`); and in a 20-stage method of order 14 the columns of F_6 (words of length <= 6 with polynomial zero) are nonzero on at least 7 stages, so the structure of Zhang's order 13 method (five zero-weight stages that carry F_6) cannot be continued.
    `realization/dirk/order14/NOTES.md`; independent check with a different certificate and negative controls in `realization/checks/dirk_order14/CHECK.md`. The supervisor tested all 16383 conditions with separate code (relative errors at most 3e-79). Not peer reviewed, not in Lean.
66. **Explicit methods with fewer stages than those stated by Zhang at orders 15, 17, 18, 19, 20 (2026-12-08, numerical): 30, 37, 41, 45, 49 stages** instead of 31, 38, 42, 46, 51. Coefficients to 80 digits in `realization/moderate/explicit2/methods/`. The lower bounds are 27, 32, 34, 37, 39 (item 49).
    Tests from the files: all rooted trees through the stated order (20,247,374 at order 20), defects at most 3.6e-61, and power series on random nonlinear systems with separate code by the supervisor, defects at most 2e-68; order p+1 fails in every case. That exact methods exist nearby is not proved (for more than 30 stages see `FUTURE_TASKS.md`, item 8b).
    The methods show that these stage counts are reachable; they are not practical: the coefficients reach 5.9e4, 2.2e8, 4.8e6, 2.3e6, 4.1e11, and some nodes lie outside [0,1].
    Construction: a first part with dense output of order 8 to 10 (from methods of Cooper and Verner, Stepanov, and Zhang) and a correction that is linear in the defect (idea of M. Moenius, doi:10.5281/zenodo.24887326), whose nodes are partly reused from the first part (idea of Zhang). New: chains of stages with nodes from the remaining moment equations, and at orders 15 and 20 one reused stage of lower order.
    No improvement at order 16 (Zhang: 34). `realization/moderate/explicit2/NOTES.md`; candidates in `realization/moderate/explicit/`. Not peer reviewed.
67. **Order 12 needs exactly 19 stages (2026-12-08): there is an explicit method of classical order 12 with 19 stages and real algebraic coefficients.** Zhang states 20 stages; the lower bound 19 is item 49. Existence is proved by hand and with ball arithmetic (two regular systems with 9 and 3 equations), and the proof was redone independently with other code.
    Two methods are stored to 100 digits in `realization/one_more/order12_nonlinear/methods/`, with exact methods within 1e-95 and 1e-97 of them: `s19_p12_small.txt` has coefficients up to 137.5, nodes between 0 and 1.07 and weights between -1.11 and 1.50; `s19_p12_first.txt` has coefficients up to 2.4e4. All 7813 order conditions hold to 1e-93 or better in separate tests, one written by the supervisor from scratch; order 13 fails.
    Structure: the defects of degree <= 4 are supported on the stages 2, 3, 4, 6, whose weights are zero. One further defect t, of degree 5, lives on the other stages. The conditions for linear problems and three scalar equations, t_19 = 0 and sum b_i t_i^2 = sum b_i c_i t_i^2 = 0, then imply all order conditions.
    Near each stored method there is a family with three free parameters, which has not been optimized. The methods do not belong to the family of linear methods of item 63.
    `realization/one_more/order12_nonlinear/NOTES.md`; proof and certificates in `realization/checks/one_more_order12_nonlinear/CHECK.md` (read line by line and rerun by the supervisor). Not peer reviewed, not in Lean.
68. **Order 15: an explicit method with 30 stages and real algebraic coefficients exists (2026-12-08).** Zhang states 31; the lower bound is 27. Proved by hand and with interval arithmetic (20 equations in 20 unknowns). `realization/moderate/cert15/erk15_30_cert.txt` is within 1e-99 of the exact method; coefficients up to 1688, weights up to 0.82, some nodes slightly above 1.
    New general tool (Theorem F): in the construction of item 66, a reused stage may have an error of lower order, if 2v >= p for its order v and the linear second part has a suitable null row. This is what saves the stage at order 15 and, numerically, at order 20.
    `realization/moderate/cert15/NOTES.md`; independent check with its own certificate, exact tests modulo primes and negative controls in `realization/checks/cert15/CHECK.md`. The supervisor tested all 141,083 order conditions of the decimal tableau with a third program (errors at most 5e-94). Not peer reviewed, not in Lean.
69. **Explicit methods of order 6 with nonnegative coefficients need at least 9 stages (2026-12-08)**, so the minimum is 9 or 10 (item 62 has 10-stage methods). It was at least 8 (item 61). Proof by hand with computer-assisted inequalities in at most three parameters.
    A 9-stage method must have one of six orders of its stages. The checker argues that four of these are impossible as well (not checked by anyone else), which leaves two. **All six are now excluded: the minimum is 10 (item 73).**
    `realization/nonneg/order6/NOTES.md`; independent check in `realization/checks/nonneg_order6/CHECK.md` (all inequalities verified again with Sturm sequences or with two programs, one in integer arithmetic; planted solutions are kept; all stored nonnegative methods satisfy the lemmas). Not peer reviewed, not in Lean.
70. **DIRK methods: order 14 needs exactly 20 stages over the reals (2026-12-08).** There are methods with 20 stages, real algebraic coefficients and classical order 14. Zhang states 21 stages; the lower bound 20 is item 58. Existence is proved by hand and with ball arithmetic (a regular system of 16 equations), and the proof was redone independently with other code.
    Three methods are stored to 91 digits in `realization/dirk/order14_nonlinear/methods/`, with exact methods within 1e-79. All 53,272 order conditions hold with errors at most 5.1e-83 (author's program and one by the supervisor); order 15 fails. Not practical: the best one has coefficients up to 1.15e4. Near each there is a family with four free parameters.
    Same structure as item 67: the defects of degree <= 5 are supported on the stages 2, 3, 4, 6, whose weights are zero; one further defect t of degree 6 lives on the other stages; t_20 = sum b_i t_i^2 = sum b_i c_i t_i^2 = 0 and the conditions for linear problems imply all order conditions.
    `realization/dirk/order14_nonlinear/NOTES.md`; proof and certificates in `realization/checks/dirk_order14_nonlinear/CHECK.md` (read by the supervisor, who also reran one certificate). Not peer reviewed, not in Lean.
71. **Order 13 needs exactly 22 stages (2026-12-08): there is an explicit method of classical order 13 with 22 stages and real algebraic coefficients.** Zhang states 23 stages; the lower bound 22 is item 49. `realization/one_more/order13_nonlinear/methods/s22_p13_first.txt` (110 digits) is within 1e-104 of the exact method. All 20,299 order conditions hold with errors at most 3.1e-104 (author's program and one by the supervisor); order 14 fails.
    Existence is proved by hand and with ball arithmetic (a regular system of 17 equations). The key lemma (conditions for linear problems and 7 scalar conditions on the defects of degrees 5 and 6 imply all order conditions) was proved by the author and again by the checker. The certificate was written by the checker; the supervisor read the proof line by line and reran it with controls.
    Near this method the 22-stage methods of order 13 form a family with exactly two parameters. Not practical: coefficients up to 1.2e5, nodes between -0.15 and 2.09. At order 12 other solutions of the equations gave much better methods (item 72); this has not been tried here.
    `realization/one_more/order13_nonlinear/NOTES.md`; proof in `realization/checks/order13_nonlinear/CHECK.md`. Not peer reviewed, not in Lean.
72. **Order-12 methods with 19 stages that are efficient in practice (2026-12-08).** From two new solutions of the equations of item 67: `s19_p12_balanced.txt` (nodes in [0,1], coefficients up to 43), `s19_p12_minerr.txt` (smallest principal error found, coefficients up to 51) and `s19_p12_smallcoef.txt` (coefficients up to 4.2, two nodes at 1.036), 110 digits each, in `realization/one_more/order12_opt/methods/`.
    All 7813 order conditions hold to 2.1e-102 or better (two programs), and exact methods near them are certified with the proof of item 67. Principal error norms (order 13, with symmetry factors) are 6.7e-8, 5.6e-8 and 1.4e-6, against 1.4e-7 for Feagin's 25-stage method.
    With constant steps and equal numbers of function evaluations (475, 950, 1900) on a Kepler orbit, a pendulum and a Lotka-Volterra system, in 45-digit arithmetic, the errors are smaller than with Feagin's method by factors of 140 to 6400 (balanced), 300 to 13,000 (minerr) and 2 to 300 (smallcoef) (supervisor's test, `realization/checks/order12_opt/`; the author's tests on other problems agree in kind, except that smallcoef loses to Feagin's method in some runs).
    Limits: no embedded method, no step-size control, few test problems; in double precision rounding errors limit what order 12 can show. `realization/one_more/order12_opt/NOTES.md`. Not peer reviewed.
73. **Explicit methods of order 6 with nonnegative coefficients need exactly 10 stages (2026-12-08).** Nine stages are impossible: all six patterns left by item 69 are excluded, and 10-stage methods exist (item 62). With item 61 the minimum is known at orders 5 and 6: 7 and 10 stages.
    Computer-assisted: for fixed values of at most four nonlinear parameters the conditions are a linear program, and dual certificates on several thousand boxes cover the whole parameter domain. One pattern is excluded by hand up to one such inequality.
    `realization/nonneg/order6b/NOTES.md`; independent check in `realization/checks/nonneg_order6b/CHECK.md` (equations and domains rederived, the author's certificates verified in integer arithmetic, and a second set of certificates for a different form of the conditions; planted solutions and the known 10-stage method are kept). Not peer reviewed, not in Lean.
74. **Order 14: there is an explicit method with 25 stages and real algebraic coefficients (2026-12-08), so the minimum is 24 or 25.** Zhang states 26 stages; the lower bound 24 is item 49. Three methods to 110 digits in `realization/one_more/order14_nonlinear2/methods/`, with exact methods within 1e-102; the best one, `s25_p14_small.txt`, has coefficients up to 478, weights up to 78 and nodes between 0 and 1.0065.
    All 53,272 order conditions hold with errors at most 3.4e-103 for the best method (author's program and one by the supervisor); order 15 fails. Existence is proved by hand and with ball arithmetic (a regular system of 18 equations); the supervisor read the proof line by line and reran the certificate.
    Structure: six zero-weight stages (2 to 7) that carry all defects of degree <= 5, and two independent defects t_1, t_2 of degree 6 on the other stages; the conditions for linear problems and sum b t_i t_j = sum b c t_i t_j = 0 imply all order conditions. Near the best method the family has exactly three parameters, none of which changes the nodes other than c_2.
    `realization/one_more/order14_nonlinear2/NOTES.md`; proof in `realization/checks/order14_nonlinear/CHECK.md`. Not peer reviewed, not in Lean.
75. **DIRK methods: order 15 needs exactly 23 stages over the reals (2026-12-08).** There are methods with 23 stages, real algebraic coefficients and classical order 15. Zhang states 24 stages; the lower bound 23 is item 58. `realization/dirk/order15/methods/s23_p15_second.txt` is within 1e-74 of an exact method; coefficients up to 1083, 14 implicit stages, four negative diagonal entries (so not for stiff problems). A second method has coefficients up to 8.5e5.
    All 141,083 order conditions hold with errors at most 6.0e-103 (author's program and one by the supervisor); order 16 fails. Existence is proved by hand and with ball arithmetic (a regular system of 20 equations). The key lemma was proved by the author and again by the checker; the certificate was written by the checker, and the supervisor read the proof line by line and reran it with controls. Near each method there is a family with at least four parameters.
    Structure: the two ends of the order-14 methods (item 70) with one more stage each, and one explicit middle stage. `realization/dirk/order15/NOTES.md`; proof in `realization/checks/dirk_order15/CHECK.md`. Not peer reviewed, not in Lean.
76. **DIRK methods, linear problems y' = M(t)y: order 16 with 25 stages (2026-12-08, numerical)**, equal to the lower bound (item 58). Two real methods to 109 digits in `realization/dirk/order16/methods/`, coefficients above 1e6. All 65,535 conditions hold in two separate programs; order 17 fails. No existence proof.
    For nonlinear problems order 16 is open between 25 and 27 stages (Zhang states 27). (Update: 25 or 26, item 81.) The structures that worked at orders 14 and 15 look overdetermined at 25 stages (unchecked counts); 26 stages were not studied. `realization/dirk/order16/NOTES.md`.
77. **Order 15: an explicit method with 29 stages (2026-12-08, numerical)**, one fewer than item 68 and two fewer than stated by Zhang (31); the lower bound is 27. `realization/one_more/order15/methods/s29_p15_first.txt`, 110 digits.
    All 141,083 order conditions hold with relative errors at most 1.4e-100; power series on three random nonlinear systems (separate code by the supervisor) agree through order 15 to 2e-94. Order 16 fails. Not practical: coefficients up to 1.9e6, weights up to 56, one node at 1.32.
    The existence of an exact method is not proved yet. A note by ChatGPT (`cgpt/order15-29-stage-construction.md`, not checked here) gives a second method of the same type, a certificate for the reduced equations and a criterion that reduces all trees to the linear conditions and three scalar equations. Not peer reviewed.
78. **Order 15: an explicit method with 28 stages (2026-12-08, numerical)**, one fewer than item 77; the lower bound is 27. `realization/one_more/order15/methods/s28_p15_first.txt`, 115 digits.
    All 141,083 order conditions hold with relative errors at most 1.4e-104; power series on three random nonlinear systems (separate code by the supervisor) agree through order 15 to 2e-92. Order 16 fails. Not practical: coefficients up to 2.5e4, weights up to 3.6e4, nodes up to 1.33. Existence is proved in item 82. Not peer reviewed.
79. **DIRK methods: order 16 with 26 stages (2026-12-08, numerical)**; Zhang states 27, and the lower bound is 25 (item 58). `realization/dirk/order16b/methods/s26_p16_first.txt`, 109 digits, coefficients up to 312, weights up to 0.81, nodes in [0,1], 16 implicit stages.
    All 376,464 order conditions hold with relative errors at most 6.0e-100; power series on three random nonlinear systems (separate code by the supervisor) agree through order 16 to 6e-96. Order 17 fails. Existence is proved in item 81. Not peer reviewed.
80. **Better methods of order 14 with 25 stages (2026-12-08, numerical)**, from a second type of right half that item 74 did not use. 110 digits, in `realization/one_more/order13_14_opt/methods/`: `s25_p14_minerr.txt` (principal error about 60 times smaller than for the best method of item 74, nodes in [0,1], coefficients up to 17810) and `s25_p14_smallcoef.txt` (coefficients up to 250, weights up to 6.4, one node at -0.022); `s25_p14_medium.txt` lies between.
    All 53,272 order conditions hold with relative errors at most 3.5e-103 (program by the supervisor), and power series on random nonlinear systems agree; order 15 fails. Existence of exact methods of this type is not proved (it is for item 74).
    In three tests with constant steps in high precision (one agent, not repeated) they are far more accurate than Feagin's 35-stage method at equal cost, but better than the 19-stage methods of order 12 (item 72) only for errors below about 1e-14 to 1e-20. So in double precision the order-12 methods remain preferable. No better method of order 13 was found. Not peer reviewed.
81. **DIRK methods: order 16 needs 25 or 26 stages (2026-12-08).** The methods of item 79 exist: within 2e-104 of `realization/dirk/order16b/methods/s26_p16_small.txt` and within 6e-103 of `s26_p16_first.txt` there are DIRK methods with 26 stages, real algebraic coefficients and classical order 16. The lower bound 25 is item 58.
    Proved by hand and with interval arithmetic (two regular systems with 18 and 8 equations; then the linear conditions and five scalar equations imply all trees). Near each method there is a family with at least five parameters.
    The proof and the certificate (own code) are by an independent checker, `realization/checks/dirk_order16/CHECK.md`; the supervisor read the proof and the program line by line and reran the certificates. Construction: `realization/dirk/order16b/NOTES.md`. This structure cannot occur with 25 stages; whether 25 stages are possible is open. Not peer reviewed, not in Lean.
82. **Order 15 needs 27 or 28 stages (2026-12-08): there is an explicit method of classical order 15 with 28 stages and real algebraic coefficients**, within 4e-111 of the one of item 78. The lower bound 27 is item 49. It replaces item 68 (30 stages).
    Proved by hand and with interval arithmetic (a regular system of 14 equations in 14 unknowns; then the linear conditions and three scalar equations imply all trees). Structure: the defects of degree <= 6 are supported on eight stages of weight zero, and two defects of degree 7 live on the other stages.
    The proof and the certificate (own code) are by an independent checker, `realization/checks/order15_28/CHECK.md`; the supervisor read the proof and the program line by line and reran the certificate. Construction: `realization/one_more/order15/NOTES.md`. For 27 stages no promising structure is known; it is open. Not peer reviewed, not in Lean.
83. **Order 21: an explicit method with 58 stages and exact real algebraic coefficients (2026-12-08, constructed by ChatGPT)**, in a number field of degree 8. The best count in this project was 60 (item 56, modulo a prime); the lower bound is 42 (item 49). `cgpt/order21/README.md`, exact tableau `s58-p21-exact.json.gz`, 150 digits in `s58-p21.txt`.
    Construction: the endpoint correction of item 56 (Theorem E of `realization/nonlinear/build/NOTES.md`, checked in `realization/checks/nonlinear/`) with the 26-stage dense block of order 10 from Stepanov's and Zhang's methods, used twice (as predictor and as adjoint system), and six further evaluations. A change of basis between stages with equal nodes makes the support condition of the theorem hold.
    The hypotheses of the theorem are verified exactly over the number field; the supervisor read the programs and reran them with the identical result. Separate tests by the supervisor: all rooted trees through order 21 hold for the exact tableau modulo two random primes, and power series on three random nonlinear systems agree to 3e-68; order 22 fails. Not practical: coefficients up to 1e15, weights up to 3e16. Not peer reviewed.
84. **Order 22: an explicit method with 62 stages and exact real algebraic coefficients (2026-12-08, constructed by ChatGPT)**, in the number field of item 83. The best count in this project was 65 (item 56, modulo a prime); the lower bound is 44 (item 49). `cgpt/order22/README.md`, 150 digits in `s62-p22.txt`. The exact tableau (8 MB) is not in the repository; `construct.py` writes it in 90 seconds.
    Construction: as in item 83, with 30 stages for the predictor and 32 for the adjoint system (the 26-stage block and six more stages), and only nine interpolation nodes (I = 2 in Theorem E).
    Checked as item 83: the supervisor read the programs and reran the exact verification with the identical result; all rooted trees through order 22 hold for the exact tableau modulo two random primes, and power series on three random nonlinear systems agree to 1e-62; order 23 fails. Not practical: coefficients up to 1e21, weights up to 2e22. Not peer reviewed.
85. **Order 21: an explicit method with 56 stages and exact real algebraic coefficients (2026-12-08, constructed by ChatGPT)**, two fewer than item 83; the lower bound is 42 (item 49). `cgpt/order21_56/README.md`, 150 digits in `s56-p21.txt`. The exact tableau (9 MB) is not in the repository; `construct.py` writes it in about a minute.
    Construction: as in item 83, but with nine interpolation nodes instead of eleven (I = 2 in Theorem E). Five of them are supplied by the 26-stage dense block itself, so four further evaluations suffice; the adjoint system keeps only the first 20 stages of the block and adds six.
    Checked as items 83 and 84: the supervisor read the program and reran the exact verification with the identical result; all rooted trees through order 21 hold for the exact tableau modulo two random primes, and power series on three random nonlinear systems agree to 2e-65; order 22 fails. Not practical: coefficients up to 5e16. Not peer reviewed.
86. **Order 16: an explicit method with 32 stages (2026-12-08, numerical)**, all rooted trees. The best count known to us was 34 (stated by D. K. Zhang); the lower bound is 29 (item 49). Coefficients up to 4,700, 110 digits. `realization/one_more/order16/NOTES.md`, method `methods/s32_p16_first.txt`.
    Construction: as for the 28-stage method of order 15 (items 78 and 82), with a new opening of 15 stages (nine stages of weight zero, one defect outside them) that depends rationally on its parameters. Eleven equations in 19 unknowns remain; they were solved numerically. (Update: 31 stages, item 95.)
    Tests by the supervisor with separate programs: all 376,464 order conditions of orders 1 to 16 hold with relative errors below 1e-102, and power series on three random nonlinear systems agree to 1e-92; order 17 fails. The existence of an exact method is not proved. Not peer reviewed.
87. **Order 22: an explicit method with 60 stages and exact real algebraic coefficients (2026-12-08, constructed by ChatGPT)**, two fewer than item 84; the lower bound is 44 (item 49). `cgpt/order22_60/README.md`, 150 digits in `s60-p22.txt`. The exact tableau (149 MB) is not in the repository; `construct.py` writes it.
    Construction: as in item 84, with only seven interpolation nodes (I = 4 in Theorem E), so that the predictor has 28 stages. The adjoint system still has 32: the first 23 stages of the dense block, five that prepare the functionals needed later (in reverse order of need), and four final ones.
    Checked as item 84: the supervisor read the programs and reran the exact verification with the identical result (about 25 minutes on a shared core); all rooted trees through order 22 hold for the exact tableau modulo two random primes, and power series on three random nonlinear systems agree to 4e-43; order 23 fails. Not practical: coefficients up to 3e20. Not peer reviewed.
88. **Order 17, DIRK: a method with 29 stages (2026-12-08, numerical)**, all rooted trees, real coefficients. The best count known to us was 30 (stated by D. K. Zhang); the lower bound is 28. 109 digits, coefficients up to 35,000. `realization/dirk/order17/NOTES.md`, method `methods/s29_p17_first.txt`.
    Construction: the left end of the 26-stage method of order 16 (items 79 and 81), followed by explicit stages 14 to 19, two of them with the same node. Six parameters remain for six equations from nonlinear trees, so the solutions are isolated, up to parameters of the stages 2 to 8.
    Tests: all 1,011,311 order conditions of orders 1 to 17 hold with relative errors below 2e-98 (the supervisor's program, run by the author), and power series on three random nonlinear systems agree to 2e-95 (run by the supervisor); order 18 fails. (Update: existence is proved, item 93.) Not peer reviewed.
89. **Order 23: an explicit method with 68 stages and exact real algebraic coefficients (2026-12-08, constructed by ChatGPT)**, in the number field of item 83. The best count in this project was 71 (item 56, modulo a prime); the lower bound is 47 (item 49). `cgpt/order23/README.md`, 150 digits in `s68-p23.txt`. The exact tableau (183 MB) is not in the repository; `construct.py` writes it.
    Construction: as in item 87, with the same last 32 stages. The 26-stage dense block is raised from order 10 to order 11 with six more stages, three of which prepare the integrals needed by the other three (in reverse order of need); four further evaluations give the eight interpolation nodes.
    Checked as item 87: the supervisor read the program and reran the exact verification with the identical result; all rooted trees through order 23 hold for the exact tableau modulo two random primes, and power series on three random nonlinear systems agree to 1e-38; order 24 fails. Not practical: coefficients up to 4e22. Not peer reviewed.
90. **Orders 21, 22, 23 and 24: explicit methods with 54, 58, 62 and 67 stages (2026-12-08, numerical)**, all rooted trees. The best counts before were 56, 60 and 68 (items 85, 87 and 89, with exact coefficients) and 76 at order 24 (item 56, modulo a prime; a variant by ChatGPT has 75, also modulo a prime); the lower bounds are 42, 44, 47 and 49 (item 49). 80 digits. `realization/moderate/explicit3/NOTES.md`, methods `erk21_54_a.txt`, `erk22_58_a.txt`, `erk23_62_a.txt`, `erk23_62_b.txt` and `erk24_67_a.txt` in `methods/` there.
    Construction: a first part with dense output and a reflected second part, as for the methods of orders 17 to 20 (item 66), with the preparation of integrals in reverse order of need (found independently in items 87 and 89) and equations for the nodes, solved numerically. At orders 21 and 22 the first part is Zhang's block of 26 stages; at orders 23 and 24 it is a new one with dense order 11 in 30 stages.
    Tests by the supervisor with two separate programs: power series on three random nonlinear systems agree to at least 1e-58 through the stated order, and the conditions of all rooted trees, tested on random elements of their spans (`realization/checks/tools/forest_random.py`), hold to 1e-66; the next order fails in both. The second program takes seconds at any order; it agrees with the enumeration of all trees on the methods of items 86 and 88, and detects a method that has order 16 only for linear problems. The existence of exact methods is not proved. Not peer reviewed.
91. **Orders 25 and 26: explicit methods with 74 and 79 stages (2026-12-08, numerical)**, all rooted trees. The best counts before were 81 and 87 (item 56, modulo a prime); the lower bounds are 52 and 54 (item 49). 80 digits. `realization/moderate/explicit3/NOTES.md`, methods `erk25_74_a.txt` and `erk26_79_a.txt` in `methods/` there.
    Construction: as item 90, with a new first part that has dense order 12 in 36 stages and starts from the 25-stage method of order 14 (item 80).
    Tests by the supervisor as for item 90: power series agree to at least 1e-58 through the stated order, the conditions of all rooted trees hold to 1e-62 on random elements of their spans, and the next order fails. Coefficients up to 1e14. The existence of exact methods is not proved. Not peer reviewed.
92. **Order 27: an explicit method with 88 stages and real algebraic coefficients (2026-12-08, constructed by ChatGPT)**. The best count in this project was 93 (item 56, modulo a prime); the lower bound is 57 (item 49). `cgpt/order27/README.md`, 85 digits in `s88-p27.txt`.
    Construction: Theorem E of item 56. The first 47 stages extend the 28-stage method of order 15 (item 82) to dense order 13 with ten interpolation nodes. The other 41 start from the reflection of the 19-stage method of order 12 (item 67), whose output row has all entries equal to one, so that the support condition of the theorem holds without a special seed. Integrals are prepared in reverse order of need, as in items 87 and 89.
    The existence of both seeds is proved (items 67 and 82). All further equations are linear with rational data and are solved exactly; the inequalities are verified with interval arithmetic. The supervisor read the program and reran it with the identical result (43 seconds). Separate tests by the supervisor on the decimal tableau: power series on three random nonlinear systems agree to 2e-34, the conditions of all rooted trees hold to 1e-55 on random elements of their spans; order 28 fails. Coefficients up to 6e19. Not peer reviewed.
93. **Order 17, DIRK: 28 or 29 stages are needed (2026-12-08): there is a DIRK method of classical order 17 with 29 stages and real algebraic coefficients**, within 1.1e-103 of the numerical method of item 88. Zhang states 30 stages; the lower bound is 28.
    Proof by hand together with interval arithmetic: two regular systems, with 25 and 8 equations, whose zeros are enclosed with Krawczyk's test; 460 numbers are certified nonzero; a lemma shows that the linear conditions and few scalar equations imply all rooted trees. The theory of the author of item 88 was derived again and completed; the certificate uses none of the author's programs, but the interval arithmetic and parts of other programs of item 81. `realization/checks/dirk_order17/CHECK.md`, 8 seconds.
    The supervisor read the proof and the programs line by line and reran the certificate. All 28 certificates with a perturbed system were refused. Not peer reviewed, not in Lean.
94. **Order 18, DIRK: a method with 32 stages (2026-12-08, numerical)**, all rooted trees, real coefficients. The best count known to us was 34 (stated by D. K. Zhang); the lower bound is 30. 109 digits. Three methods in `realization/dirk/order18b/methods/`; `s32_p18_small.txt` has coefficients up to 93,000 and weights up to 12. Structure and programs: `realization/dirk/order18/NOTES.md` and `realization/dirk/order18b/NOTES.md`.
    Construction: nine stages of weight zero and one defect, of degree 8, outside them, so that only four equations from nonlinear trees remain, in a family with five parameters.
    Tests by the supervisor with two separate programs: the conditions of all rooted trees through order 18 hold to 1e-100 on random elements of their spans, and power series on three random nonlinear systems agree to 2e-89; order 19 fails. The existence of an exact method is not proved. Not peer reviewed.
95. **Order 16: an explicit method with 31 stages (2026-12-08, numerical)**, all rooted trees, one fewer than item 86 and three fewer than stated by Zhang (34); the lower bound is 29. 115 digits, coefficients up to 1.8e7, weights up to 7,000. `realization/one_more/order16_31/methods/s31_p16_first.txt`.
    Construction: the opening of the 28-stage method of order 15 (item 82) joined to a reflected end; nine equations in nine unknowns for linear problems (`realization/one_more/order16/`), then eight equations from nonlinear trees in eight further unknowns, which were reduced by elimination to five equations in five unknowns and solved numerically.
    Tests: all 376,464 order conditions hold with relative errors below 4e-104 (the supervisor's program, run by the author). The supervisor tested the conditions of all rooted trees on random elements of their spans (2e-107) and power series on three random nonlinear systems (6e-90); order 17 fails. The existence of an exact method is not proved. Not peer reviewed.
96. **Order 24: an explicit method with 74 stages and exact real algebraic coefficients (2026-12-08, constructed by ChatGPT)**, in the number field of item 83. The numerical method of item 90 has 67 stages; this is the best count with exact coefficients. `cgpt/order24/README.md`, 150 digits in `s74-p24.txt`; `construct.py` writes the exact tableau (45 MB, not in the repository).
    Construction: as item 89, with 35 stages for the predictor, seven interpolation nodes and 39 stages for the adjoint system.
    The supervisor reran the exact construction with the identical result, and ChatGPT's test of all rooted trees modulo two primes. The supervisor's own test of all rooted trees on random elements of their spans, applied to the decimal tableau, holds to 1e-118 through order 24; order 25 fails. The program was read only in part. Not peer reviewed.
97. **Order 18: an explicit method with 40 stages (2026-12-08, numerical)**, all rooted trees, one fewer than item 66 and two fewer than stated by Zhang (42); the lower bound is 34 (item 49). 80 digits, coefficients up to 1e9, weights up to 2,500. `realization/moderate/explicit17to21/methods/s18_40_a.txt`.
    Construction: a first part of 18 stages with dense output of order 8, as in item 66. The second part satisfies only conditions for linear problems and starts with the 11-stage end of the methods of orders 14 to 16 (items 74, 82 and 95) in place of a complete method; six further stages and a chain of five follow. Six equations in eight unknowns remain. `realization/moderate/explicit17to21/NOTES.md`.
    Tests by the supervisor with two separate programs: the conditions of all rooted trees through order 18 hold to 1e-68 on random elements of their spans, and power series on three random nonlinear systems agree to 2e-70; order 19 fails. The existence of an exact method is not proved. Not peer reviewed.
98. **Order 29: an explicit method with 98 stages (2026-12-08, numerical)**, all rooted trees. The best count before was 106 (item 56, modulo a prime); the lower bound is 62 (item 49). 80 digits, coefficients up to 2e8, weights up to 2e12. `realization/moderate/explicit4/methods/erk29_98_a.txt`.
    Construction: as item 91. The first part has dense order 14 in 48 stages and starts from the 32-stage method of order 16 (item 86); the second part starts from the reflection of the 25-stage method of order 14 (item 80), an idea of item 92.
    Tests by the supervisor with two separate programs: the conditions of all rooted trees through order 29 hold to 1e-66 on random elements of their spans, and power series on three random nonlinear systems agree to 2e-57; order 30 fails. The existence of an exact method is not proved. Not peer reviewed.
99. **Order 19: an explicit method with 44 stages (2026-12-08, numerical)**, all rooted trees, one fewer than item 66 and two fewer than stated by Zhang (46); the lower bound is 37 (item 49). 80 digits, coefficients up to 790,000, weights up to 89,000. `realization/moderate/explicit17to21/methods/s19_44_a.txt`.
    Construction: as item 97, with a first part of 22 stages with dense output of order 9 that starts from Stepanov's method of order 10. The six equations were reduced by elimination to two.
    Tests by the supervisor with two separate programs: the conditions of all rooted trees through order 19 hold to 1e-70 on random elements of their spans, and power series on three random nonlinear systems agree to 6e-68; order 20 fails. The existence of an exact method is not proved. Not peer reviewed.
100. **Order 21: an explicit method with 53 stages (2026-12-08, numerical)**, all rooted trees, one fewer than item 90; the lower bound is 42 (item 49). 80 digits, coefficients up to 860,000, weights up to 1,100. `realization/moderate/explicit17to21/methods/s21_53_a.txt`.
    Construction: the second part of items 97 and 99, with the first part of 30 stages and dense order 11 of item 90.
    Tests by the supervisor with two separate programs: the conditions of all rooted trees through order 21 hold to 1e-73 on random elements of their spans, and power series on three random nonlinear systems agree to 3e-69; order 22 fails. The existence of an exact method is not proved. Not peer reviewed.
101. **Orders 29 and 30: explicit methods with 97 and 103 stages (2026-12-08, numerical)**, all rooted trees. Before: 98 at order 29 (item 98) and 111 at order 30 (item 56, modulo a prime); the lower bounds are 62 and 64 (item 49). 80 digits. `erk29_97_a.txt` and `erk30_103_a.txt` in `realization/moderate/explicit4/methods/`.
    Construction: as item 98, with a first part of 47 stages and dense order 14 that starts from the 31-stage method of order 16 (item 95).
    Tests by the supervisor with two separate programs: the conditions of all rooted trees through the stated order hold to 1e-65 on random elements of their spans, and power series on three random nonlinear systems agree to 1e-52; the next order fails. Weights up to 2e12 at order 29. The existence of exact methods is not proved. Not peer reviewed.
102. **Order 28: an explicit method with 91 stages (2026-12-08, numerical)**, all rooted trees. The best count before was 99 (item 56, modulo a prime), or 97 from the method of order 29 (item 101); the lower bound is 59 (item 49). 80 digits, coefficients up to 2e12, weights up to 4e10. `realization/moderate/explicit4/methods/erk28_91_a.txt`.
    Construction: the first part of item 101; the second part starts from the reflection of a 19-stage method of order 12 (item 67).
    Tests by the supervisor with two separate programs: the conditions of all rooted trees through order 28 hold to 2e-60 on random elements of their spans, and power series on three random nonlinear systems agree to 7e-49; order 29 fails. The existence of an exact method is not proved. Not peer reviewed.
103. **Order 27: an explicit method with 86 stages (2026-12-08, numerical)**, all rooted trees, two fewer than the exact method of item 92; the lower bound is 57 (item 49). 80 digits, coefficients up to 4e16, weights up to 3e8. `realization/moderate/explicit4/methods/erk27_86_a.txt`.
    Construction: as item 102. `realization/moderate/explicit4/NOTES.md` describes items 98 and 101 to 103 and has a table of heuristic counts up to order 40.
    Tests by the supervisor with two separate programs: the conditions of all rooted trees through order 27 hold to 1e-56 on random elements of their spans, and power series on three random nonlinear systems agree to 2e-47; order 28 fails. The existence of an exact method is not proved. Not peer reviewed.
104. **Order 19, DIRK: a method with 36 stages (2026-12-08, numerical)**, all rooted trees, real coefficients, one fewer than item 59 and two fewer than stated by Zhang (38); the lower bound is 33. 109 digits. `s36_p19_first.txt` and `s36_p19_second.txt` in `realization/dirk/order20/methods/`; notes in `realization/dirk/order20/NOTES.md`.
    Construction: as item 94, with 13 stages of weight zero at the start. No defect of degree below 10 is left on the other stages, so only conditions for linear problems have to be solved; a family with six parameters is expected.
    Tests by the supervisor with two separate programs: the conditions of all rooted trees through order 19 hold to 1e-94 on random elements of their spans, and power series on three random nonlinear systems agree to 1e-93; order 20 fails. Not practical: the second method has coefficients up to 5e8, the first up to 7e13. The existence of an exact method is not proved. Not peer reviewed.
105. **Order 24: an explicit method with 66 stages (2026-12-08, numerical)**, all rooted trees, one fewer than item 90; the lower bound is 49 (item 49). 80 digits, coefficients up to 6e7, weights up to 21. `realization/moderate/explicit5/methods/erk24_66_a.txt`.
    Construction: the first part of item 90 (30 stages, dense order 11) and a second part with one stage fewer. An identity forces one of two branches of its equations; only one of them gives methods.
    Tests by the supervisor with two separate programs: the conditions of all rooted trees through order 24 hold to 1e-70 on random elements of their spans, and power series on three random nonlinear systems agree to 2e-71; order 25 fails. The existence of an exact method is not proved. Not peer reviewed.
106. **Order 25: an explicit method with 73 stages (2026-12-08, numerical)**, all rooted trees, one fewer than item 91; the lower bound is 52 (item 49). 80 digits, coefficients up to 8e9, weights up to 2e6. `realization/moderate/explicit5/methods/erk25_73_a.txt`.
    Construction: the second part of item 105 with the first part of item 91 (36 stages, dense order 12).
    Tests by the supervisor with two separate programs: the conditions of all rooted trees through order 25 hold to 1e-62 on random elements of their spans, and power series on three random nonlinear systems agree to 1e-58; order 26 fails. The existence of an exact method is not proved. Not peer reviewed.
107. **Order 27: an explicit method with 85 stages (2026-12-08, numerical)**, all rooted trees, one fewer than item 103; the lower bound is 57 (item 49). 80 digits, coefficients up to 1e16, weights up to 15,000. `realization/moderate/explicit5/methods/erk27_85_a.txt`.
    Construction: a first part with dense order 14 in 47 stages and a reflected second part, as in item 103, with one stage fewer.
    Tests by the supervisor with two separate programs: the conditions of all rooted trees through order 27 hold to 1e-56 on random elements of their spans, and power series on three random nonlinear systems agree to 4e-54; order 28 fails. The existence of an exact method is not proved. Not peer reviewed.
108. **Order 20: an explicit method with 48 stages (2026-12-08, numerical)**, all rooted trees, one fewer than item 66; the lower bound is 39 (item 49). 80 digits, coefficients up to 1.5e8, weights up to 10,000. `realization/moderate/explicit17to21/methods/s20_48_a.txt`.
    Construction: a first part with dense order 9 in 22 stages, which starts from Stepanov's method of order 10, and a reflected second part that starts with the same 11-stage end as the methods of orders 15 and 16 (items 78 and 95). Two equations in five unknowns remain, solved numerically.
    Tests by the supervisor with two separate programs: the conditions of all rooted trees through order 20 hold to 4e-67 on random elements of their spans, and power series on three random nonlinear systems agree to 2e-62; order 21 fails. The existence of an exact method is not proved. Not peer reviewed.
109. **Order 22: an explicit method with 57 stages (2026-12-08, numerical)**, all rooted trees, one fewer than item 90; the lower bound is 44 (item 49). 80 digits, coefficients up to 5.2e9, weights up to 12,000. `realization/moderate/explicit17to21/methods/s22_57_a.txt`.
    Construction: a second part of the same kind as in item 108, with a first part with dense order 11 in 30 stages (item 90).
    Tests by the supervisor with two separate programs: the conditions of all rooted trees through order 22 hold to 2e-66 on random elements of their spans, and power series on three random nonlinear systems agree to 4e-61; order 23 fails (defects from 1e-9 to 2e-4). The existence of an exact method is not proved. Not peer reviewed.
110. **Order 26: an explicit method with 78 stages (2026-12-08, numerical)**, all rooted trees, one fewer than item 91; the lower bound is 54 (item 49). 80 digits, coefficients up to 2.6e15, weights up to 1.6e6. `realization/moderate/explicit5/methods/erk26_78_a.txt`.
    Construction: a first part with dense order 12 in 36 stages (item 91) and a reflected second part with one stage fewer.
    Tests by the supervisor with two separate programs: the conditions of all rooted trees through order 26 hold to 1e-59 on random elements of their spans, and power series on three random nonlinear systems agree to 4e-54; order 27 fails. The existence of an exact method is not proved. Not peer reviewed.
111. **Order 20, DIRK: a method with 40 stages (2026-12-08, numerical)**, all rooted trees, real coefficients, one fewer than item 64 and two fewer than stated by Zhang (42); the lower bound is 35. 109 digits, coefficients up to 1.8e8, weights up to 7,400, 24 implicit stages. `realization/dirk/order20/methods/s40_p20_first.txt`.
    Construction: as item 104, with an explicit stage in the middle part; five equations in seven nodes are solved first, and the right end is matched afterwards.
    Tests by the supervisor with two separate programs: the conditions of all rooted trees through order 20 hold to 2e-97 on random elements of their spans, and power series on three random nonlinear systems agree to 7e-92; order 21 fails (defects from 1e-9 to 4e-6). The existence of an exact method is not proved. Not peer reviewed.
112. **Order 31: an explicit method with 116 stages and real algebraic coefficients (2026-12-08, constructed by ChatGPT)**. The best count before was 118 (item 56, modulo a prime); the lower bound is 67 (item 49). It is also the best exact method known to us at orders 28 to 30. `cgpt/order31/README.md`, 85 digits in `s116-p31-exact.txt`.
    Construction: a first part with dense order 15 in 60 stages from the proved method of order 15 (item 82), and a reflected second part with 56 stages from the proved method of order 14 (item 74), joined as in item 92. New: the nodes of nine stages are the roots of a polynomial that is orthogonal on three intervals at once, so that three further values are integrated exactly. The roots are real by a sign argument.
    Checked by the supervisor: the proof was read step by step, and the programs (exact rational moment equations, ball arithmetic for all inequalities) were rerun and gave identical files. Separate numerical tests: all rooted trees through order 31 on random elements of their spans to 1e-62, and power series on three random nonlinear systems to 1e-25; order 32 fails. Coefficients up to 1.3e22. Not peer reviewed.
113. **Order 31: an explicit method with 113 stages (2026-12-08, numerical, constructed by ChatGPT)**, all rooted trees; the lower bound is 67. 88 digits, coefficients up to 1.2e17, weights up to 1.1e19. `cgpt/order31/s113-p31.txt`.
    Construction: the first part has 57 stages and starts from the 32-stage method of order 16 (item 86). One additional stage, at the mean of two stages with the same node, cancels the only quadratic error term in all rows that need it. The second part is of the same kind as in item 112.
    Tests by the supervisor with two separate programs: the conditions of all rooted trees through order 31 hold to 4e-84 on random elements of their spans, and power series on three random nonlinear systems agree to 1e-53; order 32 fails. The existence of an exact method is not proved. Not peer reviewed.
114. **Order 25: an explicit method with 72 stages (2026-12-08, numerical)**, all rooted trees, one fewer than item 106; the lower bound is 52 (item 49). 80 digits, coefficients up to 3.5e15, weights up to 1.3e8. `realization/moderate/explicit6/methods/erk25_72_a.txt`.
    Construction: the second part of item 105 and a new first part with dense order 12 in 35 stages (36 before). It starts from the 19-stage method of order 12 and satisfies 13 quadratic conditions on the stage errors, solved numerically.
    Tests by the supervisor with two separate programs: the conditions of all rooted trees through order 25 hold to 2e-59 on random elements of their spans, and power series on three random nonlinear systems agree to 4e-60; order 26 fails. The existence of an exact method is not proved. Not peer reviewed.
115. **Order 21: an explicit method with 52 stages (2026-12-08, numerical)**, all rooted trees, one fewer than item 100; the lower bound is 42 (item 49). 80 digits, coefficients up to 5.8e12, weights up to 14,000. `realization/moderate/explicit20to22/methods/s21_52_a.txt`.
    Construction: D. K. Zhang's first part with dense order 10 in 26 stages, and a reflected second part as in item 108 with one stage fewer. It starts with another 11-stage opening; with the one of item 108 this structure is impossible.
    Tests by the supervisor with two separate programs: the conditions of all rooted trees through order 21 hold to 4e-69 on random elements of their spans, and power series on three random nonlinear systems agree to 2e-58; order 22 fails. The existence of an exact method is not proved. Not peer reviewed.
116. **Order 22: an explicit method with 56 stages (2026-12-08, numerical)**, all rooted trees, one fewer than item 109; the lower bound is 44 (item 49). 80 digits, coefficients up to 1.8e8, weights up to 1,600. `realization/moderate/explicit20to22/methods/s22_56_a.txt`.
    Construction: the second part of item 115 (another solution) and a first part with dense order 11 in 30 stages (item 90).
    Tests by the supervisor with two separate programs: the conditions of all rooted trees through order 22 hold to 4e-72 on random elements of their spans, and power series on three random nonlinear systems agree to 8e-71; order 23 fails. The existence of an exact method is not proved. Not peer reviewed.
117. **Order 27: an explicit method with 84 stages (2026-12-08, numerical)**, all rooted trees, one fewer than item 107; the lower bound is 57 (item 49). 80 digits, coefficients up to 6.9e9, weights up to 1.8e8. `realization/moderate/explicit6/methods/erk27_84_a.txt`.
    Construction: a new first part with dense order 13 in 42 stages. It starts from a 25-stage method of order 14 (item 80) and satisfies 12 quadratic conditions on the stage errors, solved numerically. The second part is of the same kind as in item 110.
    Tests by the supervisor with two separate programs: the conditions of all rooted trees through order 27 hold to 3e-62 on random elements of their spans, and power series on three random nonlinear systems agree to 3e-61; order 28 fails (defects from 1e-12 to 6e-5). The existence of an exact method is not proved. Not peer reviewed.
118. **Order 17: an explicit method with 36 stages (2026-12-08, numerical)**, all rooted trees, one fewer than item 66; the lower bound is 32 (item 49). 110 digits, coefficients up to 130,000, weights up to 50,000. `realization/one_more/order17b/methods/s36_p17_first.txt`.
    Construction: two ends joined in the middle, as at order 16 (item 95). Two more stages of the left part get weight zero, so only three of ten conditions for nonlinear problems remain; they are reduced to two equations in seven parameters and solved numerically.
    Tests by the supervisor with two separate programs: the conditions of all rooted trees through order 17 hold to 2e-103 on random elements of their spans, and power series on three random nonlinear systems agree to 4e-89; order 18 fails. The existence of an exact method is not proved. Not peer reviewed.
119. **Order 28: an explicit method with 90 stages (2026-12-08, numerical)**, all rooted trees, one fewer than item 102; the lower bound is 59 (item 49). 80 digits, coefficients up to 5.7e9, weights up to 160,000. `realization/moderate/explicit6/methods/erk28_90_a.txt`.
    Construction: the first part of items 101 to 103 (dense order 14 in 47 stages) and a second part of the same kind as in item 110.
    Tests by the supervisor with two separate programs: the conditions of all rooted trees through order 28 hold to 3e-66 on random elements of their spans, and power series on three random nonlinear systems agree to 6e-60; order 29 fails (defects from 6e-10 to 0.07). The existence of an exact method is not proved. Not peer reviewed.
120. **Order 26: an explicit method with 77 stages (2026-12-08, numerical)**, all rooted trees, one fewer than item 110; the lower bound is 54 (item 49). 80 digits, coefficients up to 7.3e12, weights up to 1.6e12. `realization/moderate/explicit6/methods/erk26_77_a.txt`.
    Construction: the first part of item 114 (dense order 12 in 35 stages) and a second part of the same kind as in item 110.
    Tests by the supervisor with two separate programs: the conditions of all rooted trees through order 26 hold to 3e-69 on random elements of their spans, and power series on three random nonlinear systems agree to 7e-62; order 27 fails (defects from 2e-10 to 0.01). The existence of an exact method is not proved. Not peer reviewed.
121. **Order 29: an explicit method with 96 stages (2026-12-08, numerical)**, all rooted trees, one fewer than item 101; the lower bound is 62 (item 49). 80 digits, coefficients up to 1.5e10, weights up to 1.3e7. `realization/moderate/explicit6/methods/erk29_96_a.txt`.
    Construction: the first part of items 101 to 103 (dense order 14 in 47 stages) and a second part of the same kind as in item 110, from a method of order 14 (item 80).
    Tests by the supervisor with two separate programs: the conditions of all rooted trees through order 29 hold to 3e-61 on random elements of their spans, and power series on three random nonlinear systems agree to 2e-55; order 30 fails. The existence of an exact method is not proved. Not peer reviewed.
122. **Orders 18, 19 and 20: explicit methods with 40, 44 and 49 stages and real algebraic coefficients (2026-12-08, constructed by ChatGPT)**. At orders 18 and 19 these are the numbers of the numerical methods (items 97, 99), so their existence is now proved; at order 20 the numerical method has 48 (item 108). Zhang states 42, 46 and 51. `cgpt/exact-stage-gaps/README.md`, 85 digits in `s40-p18.txt`, `s44-p19.txt`, `s49-p20.txt`.
    Construction: the second part of items 97 and 99. Its equations are written as six equations in six unknowns with a regular zero (Krawczyk's test). First parts: Cooper and Verner's method with dense order 8 (as in item 68); dense order 9 from Stepanov's method, with six more equations; Zhang's block with dense order 10, all trees verified in exact arithmetic.
    Checked by the supervisor: the proofs were read step by step, the identities used for the second part were verified again, and all programs were rerun with identical results. Separate numerical tests: all rooted trees to 1e-70, power series to 1e-70 at orders 18 and 19 and 1e-32 at order 20 (coefficients up to 2e63 there); the next order fails. Not peer reviewed.
123. **Orders 24, 25, 26, 28, 29 and 30: explicit methods with 73, 76, 81, 94, 100 and 106 stages and real algebraic coefficients (2026-12-08, constructed by ChatGPT)**. The best exact methods before had 74 stages at order 24 (item 96), 88 at orders 25 and 26 (item 92) and 116 at orders 28 to 30 (item 112). The numerical methods have 66, 72, 77, 90, 96 and 102 stages. `cgpt/exact-stage-gaps/README.md`, files `s73-p24.txt` to `s106-p30.txt`.
    Construction: as item 92, with the proved methods of orders 12, 14 and 15 (items 67, 74, 82) as starting points. The equations are rational and linear; interval arithmetic is needed only for inequalities and ranks.
    Checked by the supervisor: the proof was read, the stage errors of the two starting methods that it uses were computed again, and all programs were rerun with identical results. Separate numerical tests: all rooted trees to 4e-57, power series to 1e-30; the next order fails in each case. Coefficients up to 9e20. Not peer reviewed.
124. **Order 30: an explicit method with 102 stages (2026-12-08, numerical)**, all rooted trees, one fewer than item 101; the lower bound is 64 (item 49). 80 digits, coefficients up to 1.3e17, weights up to 2.3e7. `realization/moderate/explicit6/methods/erk30_102_a.txt`.
    Construction: the first part of items 101 to 103 (dense order 14 in 47 stages) and a second part of the same kind as in item 110, from the 31-stage method of order 16 (item 95).
    Tests by the supervisor with two separate programs: the conditions of all rooted trees through order 30 hold to 5e-58 on random elements of their spans, and power series on three random nonlinear systems agree to 2e-53; order 31 fails. The existence of an exact method is not proved. Not peer reviewed.
125. **Order 20, DIRK: a method with 39 stages (2026-12-08, numerical)**, all rooted trees, real coefficients, one fewer than item 111 and three fewer than stated by Zhang (42); the lower bound is 35. 109 digits, coefficients up to 1.7e12, weights up to 1,500, 22 implicit stages. `realization/dirk/order20c/methods/s39_p20_first.txt`.
    Construction: as for 32 stages at order 18 (item 94). The conditions for linear problems are solved first, step by step from a small system for the nodes; then four equations for nonlinear problems remain, in a family with five parameters. `realization/dirk/order20/NOTES.md`, Section 6d.
    Tests by the supervisor with two separate programs: the conditions of all rooted trees through order 20 hold to 4e-98 on random elements of their spans, and power series on three random nonlinear systems agree to 8e-94; order 21 fails (defects from 5e-9 to 1e-6). The existence of an exact method is not proved. Not peer reviewed.
126. **Order 23: an explicit method with 61 stages (2026-12-08, numerical)**, all rooted trees, one fewer than item 90; the lower bound is 47 (item 49). 80 digits, coefficients up to 2.8e12, weights up to 15,000. `realization/moderate/explicit6/methods/erk23_61_a.txt`.
    Construction: the first part of item 90 (dense order 11 in 30 stages) and a reflected second part that starts with the opening of items 115 and 116. Five equations remain and are solved numerically.
    Tests by the supervisor with two separate programs: the conditions of all rooted trees through order 23 hold to 2e-61 on random elements of their spans, and power series on three random nonlinear systems agree to 3e-60; order 24 fails (defects from 4e-9 to 3e-4). The existence of an exact method is not proved. Not peer reviewed.
127. **Order 20: an explicit method with 47 stages (2026-12-08, numerical)**, all rooted trees, one fewer than item 108; the lower bound is 39 (item 49). 80 digits, coefficients up to 4.7e11, weights up to 1,200. `realization/moderate/explicit20b/methods/s20_47_a.txt`.
    Construction: a new first part with dense order 9 in 22 stages, which starts from a 13-stage method of order 9 of the type found by M. Moenius and satisfies three quadratic conditions on the stage errors, and a reflected second part of the same kind as in items 115 and 116.
    Tests by the supervisor with two separate programs: the conditions of all rooted trees through order 20 hold to 3e-68 on random elements of their spans, and power series on three random nonlinear systems agree to 6e-63; order 21 fails. The existence of an exact method is not proved. Not peer reviewed.
128. **Order 31: an explicit method with 110 stages (2026-12-08, numerical)**, all rooted trees, three fewer than item 113; the lower bound is 67 (item 49). 80 digits, coefficients up to 1.2e20, weights up to 1.8e9. `realization/moderate/explicit7/methods/erk31_110_a.txt`.
    Construction: a new first part with dense order 15 in 55 stages, which starts from the 32-stage method of order 16 (item 86) and satisfies quadratic conditions on the stage errors, solved numerically; and a reflected second part of the same kind as in item 124.
    Tests by the supervisor with two separate programs: the conditions of all rooted trees through order 31 hold to 1e-47 on random elements of their spans, and power series on three random nonlinear systems agree to 3e-38 (digits are lost because of the large coefficients); order 32 fails (defects from 2e-10 to 5e5). The existence of an exact method is not proved. Not peer reviewed.
129. **Order 31: an explicit method with 109 stages (2026-12-08, numerical)**, all rooted trees, one fewer than item 128; the lower bound is 67 (item 49). 80 digits, coefficients up to 1.5e22, weights up to 2.4e9. `realization/moderate/explicit7/methods/erk31_109_a.txt`.
    Construction: as item 128, with a first part of dense order 15 in 54 stages that starts from the 31-stage method of order 16 (item 95).
    Tests by the supervisor with two separate programs: the conditions of all rooted trees through order 31 hold to 5e-55 on random elements of their spans, and power series on three random nonlinear systems agree to 2e-35 (digits are lost because of the large coefficients); order 32 fails (defects from 7e-12 to 2e8). The existence of an exact method is not proved. Not peer reviewed.
130. **Order 21, DIRK: a method with 45 stages (2026-12-08, numerical)**, all rooted trees, real coefficients. It is the first DIRK method of this order in this project with fewer stages than the explicit ones (52, item 115); the lower bound is 38 (item 58). 109 digits, coefficients up to 23,000, weights up to 13,000, 30 implicit stages. `realization/dirk/order21/methods/s45_p21_first.txt`.
    Construction: the left end of the methods of orders 19 and 20 (items 104, 111) and a new middle part. The conditions for linear problems are solved first; then ten equations for nonlinear problems are solved numerically. `realization/dirk/order20c/NOTES.md`.
    Tests by the supervisor with two separate programs: the conditions of all rooted trees through order 21 hold to 4e-98 on random elements of their spans, and power series on three random nonlinear systems agree to 9e-92; order 22 fails (defects from 1e-10 to 7e-8). The existence of an exact method is not proved. Not peer reviewed.
131. **Order 24: an explicit method with 65 stages (2026-12-08, numerical)**, all rooted trees, one fewer than item 105; the lower bound is 49 (item 49). 80 digits, coefficients up to 9.1e12, weights up to 260,000. `realization/moderate/explicit7/methods/erk24_65_a.txt`.
    Construction: the first part of item 90 (dense order 11 in 30 stages) and a reflected second part that starts with the opening of items 115 and 116, as at order 23 (item 126).
    Tests by the supervisor with two separate programs: the conditions of all rooted trees through order 24 hold to 5e-62 on random elements of their spans, and power series on three random nonlinear systems agree to 4e-64; order 25 fails. The existence of an exact method is not proved. Not peer reviewed.
132. **Order 17: explicit methods with 35 stages (2026-12-08, numerical)**, all rooted trees, one fewer than item 118; the lower bound is 32 (item 49). Four methods with 110 digits in `realization/one_more/order17c/methods/`; `s35_p17_c.txt` has coefficients up to 6.8e8 and weights up to 1.6e6.
    Construction: two ends joined in the middle, with the left end of another type than in item 118 and one more stage of weight zero. The conditions for linear problems are solved first, then the few remaining ones for nonlinear problems.
    Tests by the supervisor with two separate programs, for all four methods: the conditions of all rooted trees through order 17 hold to 2e-101 on random elements of their spans, and power series on three random nonlinear systems agree to 6e-88; order 18 fails. The existence of an exact method is not proved. Not peer reviewed.
133. **Order 25: an explicit method with 71 stages (2026-12-08, numerical)**, all rooted trees, one fewer than item 114; the lower bound is 52 (item 49). 80 digits, coefficients up to 1.7e20, weights up to 1,800. `realization/moderate/explicit8/methods/erk25_71_a.txt`.
    Construction: the first part of item 114 (dense order 12 in 35 stages) and a second part of the same kind as at order 24 (item 131).
    Tests by the supervisor with two separate programs: the conditions of all rooted trees through order 25 hold to 2e-55 on random elements of their spans, and power series on three random nonlinear systems agree to 9e-55; order 26 fails (defects from 1e-7 to 4e-3). The existence of an exact method is not proved. Not peer reviewed.
134. **Orders 26, 27 and 28: explicit methods with 76, 83 and 89 stages (2026-12-08, numerical)**, all rooted trees, one fewer than items 120, 117 and 119; the lower bounds are 54, 57 and 59 (item 49). 80 digits. Methods `erk26_76_a.txt`, `erk27_83_a.txt` and `erk28_89_a.txt` in `realization/moderate/explicit8/methods/`.
    Construction: the first parts of items 114, 117 and 119 (dense orders 12, 13, 14 in 35, 42, 47 stages), and a new second part, the same structure for all three, that starts with the opening of items 115 and 116.
    Tests by the supervisor with two separate programs: the conditions of all rooted trees hold to 8e-55, 8e-56 and 4e-49 on random elements of their spans, and power series on three random nonlinear systems agree to 4e-52, 2e-54 and 6e-44; the next order fails in each case. Digits are lost because of large coefficients (up to 1e19, 1.6e17 and 4e25). The existence of exact methods is not proved. Not peer reviewed.
135. **Order 21, DIRK: a method with 43 stages (2026-12-08, numerical)**, all rooted trees, real coefficients, two fewer than item 130; the lower bound is 38 (item 58). 109 digits, coefficients up to 5.9e9, weights up to 28, 24 implicit stages. `realization/dirk/order21b/methods/s43_p21_first.txt`.
    Construction: the scheme of 39 stages at order 20 (item 125) with a new left end. The two halves are solved separately and joined by continuation; then one equation for nonlinear problems remains. `realization/dirk/order21/NOTES.md`.
    Tests by the supervisor with two separate programs: the conditions of all rooted trees through order 21 hold to 5e-100 on random elements of their spans, and power series on three random nonlinear systems agree to 2e-94; order 22 fails (defects from 4e-9 to 1e-4). The existence of an exact method is not proved. Not peer reviewed.
136. **Order 23: an explicit method with 60 stages (2026-12-08, numerical)**, all rooted trees, one fewer than item 126; the lower bound is 47 (item 49). 80 digits, coefficients up to 9.5e14, weights up to 1.3e5. `realization/moderate/explicit9/methods/erk23_60_a.txt`.
    Construction: a first part of dense order 11 in 30 stages, and a second part that starts with an opening of `realization/moderate/explicit20to22/`, reduced by hand to seven equations in eight unknowns. An earlier search for 60 stages without success had used a singular system of equations (stated by the agent, not checked separately).
    Tests by the supervisor with separate programs: the conditions of all rooted trees through order 23 hold to 9e-60 on random elements of their spans, and power series on three random nonlinear systems agree to 9e-60; order 24 fails (defects from 2e-8 to 7e-3). The existence of an exact method is not proved. Not peer reviewed.
137. **Order 16: the 31-stage explicit method exists (2026-12-08, proved by ChatGPT)**, with real algebraic coefficients, within 5e-109 of the numerical one of item 95. Its order is exactly 16; the lower bound is 29 (item 49). Zhang states 34. `realization/checks/orders16_21_exact/PROOF.md`, programs in `cgpt/priority-work/`.
    Proof: two systems of equations (ten and eight unknowns) have isolated zeros by interval arithmetic (Krawczyk's test); the rest is by hand.
    Checked by a separate agent (`CHECK.md` in the same folder): all steps rederived, no repair needed; own programs with other equations confirm the zero, the ranks and the coefficients. The supervisor reran the programs and tested all rooted trees numerically. Not peer reviewed.
138. **Order 21: an explicit method with 52 stages and real algebraic coefficients (2026-12-08, proved by ChatGPT)**, the number of stages of the numerical method of item 115 and four fewer than item 85; the lower bound is 42 (item 49). Its order is exactly 21. `cgpt/priority-work/s52-p21.txt` (enclosed to 85 digits), proof in `realization/checks/orders16_21_exact/PROOF.md`.
    Proof: an exact first part (dense order 10 in 26 stages) and an exact opening in a number field, seven equations solved with interval arithmetic, and Theorem E of `realization/nonlinear/build/NOTES.md`.
    Checked by a separate agent (`CHECK.md` in the same folder): correct after one small repair in the argument of a program, which changes no number; own programs confirm the zero for 24 equations without eliminations, the opening on all 1023 words and the first part modulo three primes. The derivation of the first part was not rederived. The supervisor reran the programs and tested all rooted trees numerically. Not peer reviewed.
139. **Order 22, DIRK: a method with 47 stages (2026-12-08, numerical)**, all rooted trees, real coefficients, the first DIRK method of order 22 in this project; the lower bound is 40 (item 58). 109 digits, coefficients up to 1.4e10, weights up to 7,200, 26 implicit stages. `realization/dirk/order22b/methods/s47_p22_first.txt`.
    Construction: the two-ended structure of 43 stages at order 21 (item 135) with longer ends. First a family of methods of order 22 for linear problems (`realization/dirk/order22/`), then five more equations for nonlinear problems, solved in one of about 140 runs of the last version of the search. `realization/dirk/order22b/NOTES.md`.
    Tests by the supervisor with two separate programs: the conditions of all rooted trees through order 22 hold to 6e-96 on random elements of their spans, and power series on three random nonlinear systems agree to 2e-88; order 23 fails (defects from 9e-8 to 1e-3). The existence of an exact method is not proved. Not peer reviewed.
140. **Order 29: an explicit method with 94 stages (2026-12-08, numerical)**, all rooted trees, two fewer than item 121; the lower bound is 62 (item 49). 80 digits, coefficients up to 1.6e18, weights up to 1.4e10. `realization/moderate/explicit12/methods/erk29_94_a.txt`; a method with 95 stages is in the same folder.
    Construction: the first part of item 121 (dense order 14 in 47 stages) and a new second part, two stages shorter, that starts with an opening of `realization/moderate/explicit20to22/`. Found with the search of `realization/moderate/explicit10/` (groups of equations solved one after another, with pools of partial solutions).
    Tests by the supervisor with two separate programs: the conditions of all rooted trees through order 29 hold to 2e-57 on random elements of their spans, and power series on three random nonlinear systems agree to 5e-51; order 30 fails (defects from 6e-9 to 1.2). The method with 95 stages passes the same tests (2e-53 and 4e-45). The existence of an exact method is not proved. Not peer reviewed.
141. **Order 22: an explicit method with 56 stages and real algebraic coefficients (2026-12-08, proved by ChatGPT)**, the number of stages of the numerical method of item 116 and four fewer than item 87; the lower bound is 44 (item 49). Its order is exactly 22. `cgpt/priority-work/s56-p22.txt` (enclosed to 85 digits, coefficients up to 1.2e5, weights up to 121), proof in `realization/checks/order22_exact/PROOF.md`.
    Proof: a first part of dense order 11 in 30 stages that starts from the proved method of order 12 with 19 stages (item 67), fourteen equations solved with interval arithmetic; then the second part of item 138 with seven equations, uniformly in the enclosed nodes of the first part, and Theorem E of `realization/nonlinear/build/NOTES.md`.
    Checked by a separate agent (`CHECK.md` in the same folder): correct after the same small repair as in item 138, and with a full proof of a lemma that was only sketched; no number changes. Own programs confirm both zeros with other systems of equations (17 and 24 equations) and the coefficients. The supervisor reran the programs and tested all rooted trees numerically. Not peer reviewed.
142. **Order 18: an explicit method with 39 stages (2026-12-08, numerical)**, all rooted trees, one fewer than items 97 and 122 and three fewer than stated by Zhang (42); the lower bound is 34 (item 49). 110 digits, coefficients up to 9.1e7, weights up to 2,500. `realization/moderate/explicit18two/methods/s39_p18_first.txt`.
    Construction: a left end, four middle stages and a reflected right end (18 + 4 + 17 stages), as in our explicit methods up to order 17 and the DIRK methods up to order 22, instead of the two-part construction of item 97. The left end has 13 stages of weight zero, so that no further equations for nonlinear problems remain. The idea came from comparing the dimensions of the defect spaces of explicit and DIRK methods (`figures/structure/README.md`, Section 2).
    Tests by the supervisor with two separate programs: the conditions of all rooted trees through order 18 hold to 1e-101 on random elements of their spans, and power series on three random nonlinear systems agree to 5e-90; order 19 fails (defects from 0.02 to 700). The existence of an exact method with 39 stages is not proved; with 40 stages it is (item 122). Not peer reviewed.
143. **Order 30: an explicit method with 101 stages (2026-12-08, numerical)**, all rooted trees, one fewer than item 124; the lower bound is 64 (item 49). 80 digits, coefficients up to 4e24, weights up to 1.7e7. `realization/moderate/explicit12/methods/erk30_101_a.txt`.
    Construction: the first part of item 129 (dense order 15 in 54 stages) and a second part of the same structure as in item 140, solved again for the nodes of this first part, with the nonsingular form of the equations from `realization/moderate/explicit11/NOTES.md`, Section 5.
    Tests by the supervisor with two separate programs: the conditions of all rooted trees through order 30 hold to 2e-51 on random elements of their spans, and power series on three random nonlinear systems agree to 3e-37 (digits are lost because of the large coefficients); order 31 fails (defects of 4e-7, and from 3 to 3e8). The existence of an exact method is not proved. Not peer reviewed.
144. **Order 19: an explicit method with 43 stages (2026-12-08, numerical)**, all rooted trees, one fewer than items 99 and 122 and three fewer than stated by Zhang (46); the lower bound is 37 (item 49). 110 digits, coefficients up to 6.5e16, weights up to 800,000. `realization/moderate/explicit19two/methods/s43_p19_first.txt`.
    Construction: built from both ends like item 142, with the analog of the left end of the DIRK methods of order 21 (item 135).
    Tests by the supervisor with two separate programs: the conditions of all rooted trees through order 19 hold to 6e-97 on random elements of their spans, and power series on three random nonlinear systems agree to 6e-84; order 20 fails (defects from 1e-8 to 0.2). The existence of an exact method with 43 stages is not proved; with 44 stages it is (item 122). Not peer reviewed.
145. **Order 17: the 35-stage explicit methods exist (2026-12-08, proved by ChatGPT)**, with real algebraic coefficients, within 2e-107 (relative) of the four numerical ones of item 132. Their order is exactly 17; the lower bound is 32 (item 49). Zhang states 38. `realization/checks/order17_exact/PROOF.md`, programs in `cgpt/certify-17-20-23/`.
    Proof: two systems of equations (twelve and eight unknowns) have isolated zeros by interval arithmetic. The condition that had only been tested numerically (b(tv) = 0 for all defects v of degree 9) is now proved by hand with one certified determinant.
    Checked by a separate agent (`CHECK.md` in the same folder): correct; three steps that were not written down or not certified are supplied there, and no number changes. Own programs with other equations (65 and 8) confirm the zeros and the coefficients for all four methods. The supervisor reran the programs. Not peer reviewed.
146. **Order 20: the 47-stage explicit method exists (2026-12-08, proved by ChatGPT)**, with real algebraic coefficients, within 5e-80 (relative) of the numerical one of item 127, two fewer stages than the exact method of item 122. Its order is exactly 20; the lower bound is 39 (item 49). Zhang states 51. `cgpt/certify-17-20-23/s47-p20.txt` (enclosed to 85 digits), proof in `realization/checks/orders20_23_exact/PROOF.md`.
    Proof: the nodes shared by the two parts are isolated by one system of 13 equations with interval arithmetic; then the first part (dense order 9 in 22 stages, from a method of order 9 with 13 stages) by eleven equations, uniformly in these nodes; the second part is that of item 138 with a shorter chain; Theorem E of `realization/nonlinear/build/NOTES.md`.
    Checked by a separate agent (`CHECK.md` in the same folder): correct after the same small repair as in item 138; no number changes. Own programs with other systems (40 and 16 equations) confirm the zeros and the coefficients. The supervisor reran the programs and tested all rooted trees numerically. Not peer reviewed.
147. **Order 23: the 60-stage explicit method exists (2026-12-08, proved by ChatGPT)**, with real algebraic coefficients, within 5e-80 (relative) of the numerical one of item 136, eight fewer stages than the exact method of item 89. Its order is exactly 23; the lower bound is 47 (item 49). `cgpt/certify-17-20-23/s60-p23.txt` (enclosed to 85 digits), proof in `realization/checks/orders20_23_exact/PROOF.md`.
    Proof: the first part is that of item 141 at another zero of the same fourteen equations; the second part (30 stages) follows from the seven equations of item 136, solved with interval arithmetic uniformly in the nodes of the first part; Theorem E.
    Checked by the same agent as item 146, with the same repair. Own programs (17 and 38 equations) confirm the zeros and the coefficients. The supervisor reran the programs and tested all rooted trees numerically. Not peer reviewed.
148. **Order 18: the 39-stage explicit method exists (2026-12-08, proved by ChatGPT)**, with real algebraic coefficients, within 1.3e-107 (relative) of the numerical one of item 142, one fewer stage than the exact method of item 122. Its order is exactly 18; the lower bound is 34 (item 49). Zhang states 42. Proof in `realization/checks/orders18_19_exact/PROOF.md`, programs in `cgpt/certify-18-19/`.
    Proof: interval arithmetic isolates the nodes of the left end (four equations), then the scale, the nodes and the middle stages (six equations); the two ends are joined by identities for integration and multiplication, and products of stage errors are excluded by their supports and two certified ranks.
    Checked by a separate agent (`CHECK.md` in the same folder): correct; five steps that were not written down are supplied there, and no number changes. Own programs with other systems (5 and 20 equations) and a shorter proof of the conditions for linear problems confirm the result. The supervisor reran all programs and tested all rooted trees numerically. Not peer reviewed.
149. **Order 19: the 43-stage explicit method exists (2026-12-08, proved by ChatGPT)**, with real algebraic coefficients, within 7e-98 (relative) of the numerical one of item 144, one fewer stage than the exact method of item 122. Its order is exactly 19; the lower bound is 37 (item 49). Zhang states 46. Proof and programs as in item 148. With this, the best known explicit methods of all orders up to 23 are exact.
    Proof: as in item 148, with three systems of three, one and four equations. One more condition on the squares of the stage errors remains; it is solved in closed form by mixing two stages with equal nodes.
    Checked by the same agent as item 148: correct, with the same added steps. Own programs (4, 6 and 32 equations) confirm the zeros and the coefficients. The supervisor reran all programs and tested all rooted trees numerically. Not peer reviewed.
150. **Order 16 with 29 stages: one end is enough, and one of its two main types is impossible (2026-12-08)**, for explicit methods and already for linear problems. The lower bound at order 16 stays 29. `realization/one_more/order16_29/NOTES.md` (Proposition 1, Theorem 2).
    With F_k = the stage errors of words of length at most k: with 29 stages both ends must have dim F_5, ..., F_8 = 5, 7, 9, 11 and satisfy one more condition. If dim F_4 = 3 and the first twelve stages are of "type B" (one of two types) and not degenerate, then dim F_8 is at least 12. Four kinds of ends remain open.
    Proved by hand over every field of characteristic 0, checked by a separate agent, who proved the quoted facts and one equation anew (`realization/checks/order16_end/CHECK.md`), with a control by enumeration modulo 19, 31 and 43. Not peer reviewed.
151. **Order 16 needs at least 30 stages (2026-12-08)**, for explicit methods, already for linear problems y' = M(t)y, over every field of characteristic 0. The bound was 29 (item 49); the best known method has 31 (items 95, 137), so the minimum is 30 or 31. `realization/one_more/order16_29b/NOTES.md`.
    Proof: by item 150, 29 stages force the dimensions of the spaces of stage errors at both ends of the method. These fix the nodes and the couplings of the middle stages so far that the conditions from the two ends contradict each other. By hand, with three small exact computations. The argument does not apply to orders 12 and 14, and the general bound of item 49 is not changed.
    Checked three times, separately: line by line (`realization/checks/order16_lower_a/CHECK.md`), from the statements with searches for counterexamples (`realization/checks/order16_lower_b/CHECK.md`), and by ChatGPT (`cgpt/order16-proof-check/README.md`). No wrong step; a few omissions of one line each were closed. Not peer reviewed, not formalized.
152. **Order 30: an explicit method with 100 stages (2026-12-08, numerical)**, all rooted trees, one fewer than item 143; the lower bound is 64 (item 49). 80 digits, coefficients up to 1.5e28, weights up to 1.8e10. `realization/moderate/explicit12/methods/erk30_100_a.txt`.
    Construction: the first part of items 121 and 140 (dense order 14 in 47 stages) and a longer second part of the kind used in item 140, found after about 2.7 hours on one core with the equations that also gave item 143.
    Tests by the supervisor with two separate programs: the conditions of all rooted trees through order 30 hold to 7e-53 on random elements of their spans, and power series on three random nonlinear systems agree to 9e-41 (digits are lost because of the large coefficients); order 31 fails (defects of 1e-9, and from 5e7 to 3e17). The existence of an exact method is not proved. Not peer reviewed.
153. **Better lower bounds from order 18 on (2026-12-08): 35 stages at order 18, 5q-9 for p = 2q >= 20 and 5q-6 for p = 2q+1 >= 19**, for explicit methods, already for linear problems y' = M(t)y, over every field of characteristic 0. That is 35, 39, 41, 44, 46, 49, 51, 54, 56, 59, 61, 64, 66, 69 at orders 18 to 31; one more than item 49 at order 18, two more from order 19 on. Together with item 51 the bound is two larger at every order from 32 to 100, for example 96 at order 40 and 328 at order 100 (`figures/lower_bounds_100.txt`). `realization/growth9b/NOTES.md`, with parts of `realization/growth9/NOTES.md`.
    Proof: with F_k as in item 49, dim F_9 is at least 14 and not only 13, at each end of the method separately. If it were 13, there would be two stages of each of the orders 7 and 8 followed by two stages of order at least 9 (the order of a stage is the largest k for which it adds nothing new to F_k), and the rows of these six stages contradict each other. The beginning of the method is treated case by case, by hand, with two small exact computations.
    Checked twice in full, separately: `realization/checks/growth9b/CHECK.md` and, by ChatGPT, `cgpt/growth9-proof-check/README.md`; the first part also in `realization/checks/growth9/CHECK.md`. No wrong step; several short omissions were closed. Searches for counterexamples on small blocks of stages found none. The best methods of orders 20 to 30 have an end with dim F_9 = 14 (numerically), so 14 cannot be improved at one end alone. The numbers up to order 100 were computed in two ways (`realization/growth9b/count9.py`). Not peer reviewed, not formalized.
154. **Order 24: the 65-stage explicit method exists (2026-12-08, proved by ChatGPT)**, with real algebraic coefficients, within 5e-80 (relative) of the numerical one of item 131, eight fewer stages than the exact method of item 123. Its order is exactly 24; the lower bound is 51 (item 153). `cgpt/certify-24/s65-p24.txt` (absolute errors below 1e-88), proof in `realization/checks/orders24_25_exact/PROOF.md`.
    Proof: the first part (dense order 11 in 30 stages) is that of item 141; the second part (35 stages) follows from eleven equations, solved with interval arithmetic uniformly in the nodes of the first part; Theorem E of `realization/nonlinear/build/NOTES.md`.
    Checked by a separate agent (`CHECK.md` in the same folder): correct, no gap found. Own programs with another system (109 equations for the second part) confirm the zero and the coefficients. The supervisor reran the programs and tested all rooted trees numerically. Not peer reviewed.
155. **Order 25: the 71-stage explicit method exists (2026-12-08, proved by ChatGPT)**, with real algebraic coefficients, within 6e-68 (relative) of the numerical one of item 133, five fewer stages than the exact method of item 123. Its order is exactly 25; the lower bound is 54 (item 153). `cgpt/certify-24/s71-p25.txt` (absolute errors below 1e-88), proof as in item 154. With this, the best known explicit methods of all orders up to 25 are exact.
    Proof: the first part has dense order 12 in 35 stages. By hand, only thirteen conditions on products of stage errors are needed in addition to those for linear problems; they are solved with interval arithmetic. The second part (36 stages) is as in item 154 with one more stage at its end.
    Checked by the same agent as item 154: correct, one misprint in the text. Own programs (101 and 109 equations) confirm the zeros and the coefficients, and the order conditions of the first part were enclosed for all 7813 forests with at most 11 vertices. The supervisor reran the programs and tested all rooted trees numerically. Not peer reviewed.
156. **Order 28: an explicit method with 88 stages (2026-12-08, numerical)**, all rooted trees, one fewer than item 134; the lower bound is 61 (item 153). 80 digits, coefficients up to 1.3e15, weights up to 2.8e9. `realization/moderate/explicit13/methods/erk28_88_a.txt`.
    Construction: a first part of dense order 13 with 41 stages and a second part with 47 stages of the kind used in item 140 (item 134: dense order 14 with 47 stages, and a second part of one order less with 42 stages). Two earlier zeros of the equations for 88 stages were no methods, because one condition at a repeated node was missing; the corrected equations are in `realization/moderate/explicit13/NOTES.md`, Section 2.
    Tests by the supervisor with two separate programs: the conditions of all rooted trees through order 28 hold to 3e-64 on random elements of their spans, and power series on three random nonlinear systems agree to 3e-61; order 29 fails (defects of 2, and from 3e-3 to 4e5). The existence of an exact method is not proved. Not peer reviewed.
157. **Better lower bounds for DIRK methods from order 34 on (2026-12-08)**, already for linear problems y' = M(t)y, for every diagonal of A and over every field of characteristic 0: 71, 75, 77, 80, 83, 87, 89 stages at orders 34 to 40 (before: 70, 73, 75, 78, 80, 83, 85), 121 at order 50 and 317 at order 100. All orders from 34 to 100 are in `realization/checks/dirk_lower2b/dirk_bounds_100.txt`; up to order 33 the bounds of item 58 are unchanged. `realization/dirk/lower2/NOTES.md`, and Section 3 of `realization/checks/dirk_lower2b/CHECK.md` for orders 48 to 100.
    Proof: if F_k, F_(k+1), F_(k+2) (the stage errors of words of length at most k, k+1, k+2) grow by g and then by h dimensions, k cannot be larger than a number N(g,h); for g = h = 2 it is 14. By hand, with a finite count by program. Also, 25 or 26 stages at order 16, and 28 stages at order 17, are possible only with an explicit stage at both ends of the method.
    The minimum at order 16 stays 25 or 26. Two 25-stage tableaux of order 16 for linear problems are known numerically, so a proof of 26 very probably needs the conditions for nonlinear problems.
    The theorems were checked by two separate agents (`realization/checks/dirk_lower2/CHECK.md`, `realization/checks/dirk_lower2b/CHECK.md`). The extension to all g, h was found by the first, proved by the second and followed by the supervisor; their programs agree. Not peer reviewed, not formalized.
158. **Order 26: the 76-stage explicit method exists (2026-12-08, proved by ChatGPT)**, with real algebraic coefficients, within 4e-66 (relative) of the numerical one of item 134, five fewer stages than the exact method of item 123. Its order is exactly 26; the lower bound is 56 (item 153). `cgpt/certify-26-27/s76-p26.txt` (absolute errors below 1e-88), proof in `realization/checks/orders26_27_exact/PROOF.md`.
    Proof: the first part (dense order 12 in 35 stages) is that of item 155; the second part (41 stages) follows from twelve equations, solved with interval arithmetic uniformly in the nodes of the first part; Theorem E of `realization/nonlinear/build/NOTES.md`.
    Checked by a separate agent (`CHECK.md` in the same folder): correct, no gap found. Own programs with another system (155 equations for the second part) confirm the zero and the coefficients. The supervisor reran the programs and tested all rooted trees numerically. Not peer reviewed.
159. **Order 27: the 83-stage explicit method exists (2026-12-08, proved by ChatGPT)**, with real algebraic coefficients, within 7e-69 (relative) of the numerical one of item 134, five fewer stages than the exact method of item 92. Its order is exactly 27; the lower bound is 59 (item 153). `cgpt/certify-26-27/s83-p27.txt` (absolute errors below 1e-88), proof as in item 158. With this, the best known explicit methods of all orders up to 27 are exact.
    Proof: the first part has dense order 13 in 42 stages. It starts with a 25-stage method of order 14 (`realization/one_more/order13_14_opt/methods/s25_p14_minerr.txt`) whose existence is proved here too; its second half differs from that of the 25-stage methods proved before. Twelve conditions on products of stage errors are needed for the dense output. The second part is as in item 158.
    Checked by the same agent as item 158: correct, no gap found. Own programs (60, 45 and 155 equations) confirm the zeros and the coefficients. The order conditions were enclosed for each of the 53,272 rooted trees of orders 1 to 14 (the 25-stage method) and for all 20,299 forests with at most 12 vertices (the first part). The supervisor reran the programs and tested all rooted trees numerically. Not peer reviewed.
160. **Better lower bounds from order 22 on (2026-12-08): 6q-19 stages for p = 2q >= 18 and 6q-16 for p = 2q+1 >= 19, one more if q is odd**, for explicit methods, already for linear problems y' = M(t)y, over every field of characteristic 0. That is 47, 51, 53, 56, 59, 63, 65, 68, 71, 75 at orders 22 to 31 (item 153: 46, 49, 51, 54, 56, 59, 61, 64, 66, 69), 101 at order 40 and 334 at order 100. Up to order 21 nothing changes. All orders up to 100: `figures/lower_bounds.txt` (the table of item 153 is kept in `figures/lower_bounds_100.txt`). `realization/growth10/NOTES.md`.
    Proof: with F_k as in item 153, dim F_(k+2) is at least dim F_k + 5 for every k >= 9 (item 51 had this from k = 14 on). If F_k grew by two dimensions twice in a row, the conditions on polynomials of degree at most k could be met only for k <= 9, as a count of the stages before and after the first row that acts as zero on polynomials shows; k = 9 is excluded separately.
    Checked twice, separately (`realization/checks/growth10/CHECK.md` and, by ChatGPT, `cgpt/growth10-proof-check/README.md`). Both found the same two gaps in the first version, and each closed them: one by hand, with different arguments, the other (k = 9 only) by an exact computation; the first check also has a proof by hand for it. The bounds were computed with three separate programs. Not peer reviewed, not formalized.
161. **Better lower bounds from order 32 on (2026-12-08): 78, 82, 85, 89, 92, 96, 99, 103, 106 stages at orders 32 to 40**, for explicit methods, already for linear problems y' = M(t)y, over every field of characteristic 0 (item 160: 77, 80, 83, 87, 89, 92, 95, 99, 101). 141 at order 50 and 340 at order 100; all orders up to 100: `figures/lower_bounds.txt`. Up to order 31 nothing changes. `realization/growth11/NOTES.md`.
    Proof: with F_k as in item 153, if dim F_(k+1) = dim F_k + 2 for some k >= 13, then dim F_(k+2) is at least dim F_(k+1) + 4. By hand, in the same way as item 160: with at most three stages of order exactly k+1 at most eleven independent rows come before the first row that acts as zero on polynomials.
    Checked twice, separately (`realization/checks/growth11a/CHECK.md`, `realization/checks/growth11b/CHECK.md`). Both found and closed the same small gap; the second proved the main lemmas in its own way and searched for counterexamples modulo primes (none found). The bounds were computed with three separate programs. Not peer reviewed, not formalized.
162. **Order 31: an explicit method with 107 stages (2026-12-08, numerical)**, all rooted trees, two fewer than item 129; the lower bound is 75 (item 160). 110 digits, coefficients up to 1.9e38, weights up to 7.5e8. `realization/moderate/explicit13/methods/erk31_107_a.txt`.
    Construction: the first part of item 129 (dense order 15 in 54 stages) and a second part with 53 stages of the kind used in item 152. The search started from solutions of the equations of item 152 (order 30), which have the same form; it found the first solution after about 1.6 hours on four cores. Of 188 solutions built in high precision the one with the smallest coefficients is stored.
    Tests by the supervisor with two separate programs: the conditions of all rooted trees through order 31 hold to 5e-68 on random elements of their spans, and power series on three random nonlinear systems agree to 2e-43 (digits are lost because of the large coefficients); order 32 fails (defects of 4e-9, and from 1e5 to 8e14). The existence of an exact method is not proved. Not peer reviewed.
163. **Better lower bounds at orders 20 to 30 (2026-12-09): 42, 46, 48, 51, 54, 58, 60, 63, 66, 70, 72 stages**, for explicit methods, already for linear problems y' = M(t)y, over every field of characteristic 0 (item 160: 41, 44, 47, 51, 53, 56, 59, 63, 65, 68, 71). In formulas: 6q-18 for p = 2q >= 20; 6q-14 for even q and 6q-15 for odd q, p = 2q+1 >= 19. The bounds at the other orders up to 100 do not change (`figures/lower_bounds.txt`). `realization/growth12/NOTES.md`.
    Proof: with F_k as in item 153, dim F_10 is at least 17 at each end of the method if p >= 20 (before: 16). If it were 16, the dimensions of F_5, ..., F_9 would be 5, 7, 9, 11, 14 or one of four other sequences. The four others are excluded as in item 160, now also for k = 8. In the first case the orders of the stages from 13 on are forced, and the stages 18 to 21 contradict each other. By hand.
    Checked twice, separately (`realization/checks/growth12a/CHECK.md`, `realization/checks/growth12b/CHECK.md`). Both found that one formula was quoted wrongly, and proved it. Searches for counterexamples modulo primes found none; the best methods have ends with dim F_10 = 18 (numerically). The bounds were computed with three separate programs. Not peer reviewed, not formalized.
164. **Order 18 needs at least 36 stages (2026-12-09)**, for explicit methods, already for linear problems y' = M(t)y, over every field of characteristic 0. The bound was 35 (item 153); the best known method has 39 (item 148). With item 163 at least 6q-18 stages are needed at every order p = 2q >= 18. `realization/one_more/order18_35/NOTES.md`, `realization/one_more/order18_35b/NOTES.md`.
    Proof: with 35 stages the dimensions of F_5, ..., F_9 (item 153) are 5, 7, 9, 11, 14 at both ends of the method, as at order 16 with 29 stages (item 151). The stages 16 to 20 belong to both ends. By hand, this leaves three systems of polynomial equations for the coefficients of one polynomial of degree 5 to 8 and a few other numbers. They have no common zero: in each of the twelve cases one monomial that cannot vanish is a combination of the equations, shown by exact linear algebra over the rational numbers (two minutes on one core).
    Checked twice, separately (`realization/checks/order18_35a/CHECK.md`, `realization/checks/order18_35b/CHECK.md`): the part by hand by both, with a few omissions closed (one missing case had been found and proved before); the exact computation was repeated with separate programs, and once more by the supervisor. All statements about one end hold at 25 ends of stored methods. Not peer reviewed, not formalized.
165. **Better lower bounds for DIRK methods from order 26 on (2026-12-09): 51, 55, 57, 60, 63, 66, 69, 72 stages at orders 26 to 33** (item 58: 50, 53, 55, 58, 60, 63, 65, 68), already for linear problems y' = M(t)y, for every diagonal of A and over every field of characteristic 0. 75, 78, 81, 84, 87, 90, 93 at orders 34 to 40 (item 157: 71, 75, 77, 80, 83, 87, 89), 125 at order 50 and 321 at order 100. Orders 12 to 25 do not change. All values: `realization/dirk/lower3/dirk_bounds.txt`. `realization/dirk/lower3/NOTES.md`.
    Proof: at an end of the method with an explicit first stage, dim F_(k+2) is at least dim F_k + 5 for every k >= 11 (before: k >= 15). The argument of item 160 is carried over to methods with diagonal entries; only stages of order exactly k+1 can be implicit and still act on polynomials in a new way. By hand.
    Checked twice, separately (`realization/checks/dirk_lower3a/CHECK.md`, `realization/checks/dirk_lower3b/CHECK.md`). One real gap in a lemma was closed in two different ways; searches for counterexamples modulo primes found none. The bounds were computed with three separate programs. Not peer reviewed, not formalized.
166. **Order 17 needs at least 33 stages (2026-12-09)**, for explicit methods, already for linear problems y' = M(t)y, over every field of characteristic 0. The bound was 32 (item 49); the best known methods have 35 (item 145). `realization/one_more/order17_32/NOTES.md`.
    Proof: as for order 18 (item 164). With 32 stages the dimensions of F_5, ..., F_9 (item 153) are 5, 7, 9, 11, 14 at both ends of the method. One stage error of one end is then a row of the other end, and the stages 16 and 17 leave only two small systems of polynomial equations. They have no admissible zero, by exact linear algebra over the rational numbers (twelve cases).
    Checked twice, separately (`realization/checks/order17_32a/CHECK.md`, `realization/checks/order17_32b/CHECK.md`): the part by hand by both, with small omissions closed; the second check did the exact computation with its own equations (`exact17.py` there), and the supervisor reran it. All statements about one end hold at 25 ends of stored methods. Not peer reviewed, not formalized.
167. **Order 17, DIRK: tableaux with 28 stages satisfy all conditions for linear problems y' = M(t)y (2026-12-09, numerical).** Two real ones are stored with 109 digits, `lin17_s28_a.txt` and `lin17_s28_b.txt` in `realization/dirk/order17_28/methods/`. They are not methods of order 17 for nonlinear problems (conditions of order 7 already fail). So the minimum for DIRK methods of order 17 stays 28 or 29 (item 93), and a proof that 28 stages do not suffice very probably needs the conditions for nonlinear problems, as at order 16 (item 157). For explicit methods of order 17 linear problems did suffice to raise the bound (item 166).
    All 131,071 conditions of orders 1 to 17 (words in A and C) hold to 1e-96 (relative) in a test by the supervisor with a separate program, and order 18 fails. The existence of exact tableaux is not proved. `realization/dirk/order17_28/NOTES.md`, `realization/checks/dirk_order17_28/words_own.py`. Not peer reviewed.
168. **Connections to other fields, and a 7-stage method of order 6 and depth 6 (2026-12-09).** Survey `realization/connections/NOTES.md` (continues `CONNECTIONS.md` there). Ranked: (1) effective order as the least length in the conjugacy class of the exact flow in the Butcher group: p <= S_eff(p) <= S(p), growth open; (2) parallel RK, least number P(p) of processors for order p in p sequential steps (an open question of Norsett and Simonsen, 1989, restated by van der Houwen and Sommeijer, 1990): our lower bounds give (S(p)-1)/(p-1) <= P(p) <= ceil(p/2), so P(p) >= 2 for p >= 5, >= 3 for 18 <= p <= 100, >= 4 for 61 <= p <= 100 (**correction, 2026-12-09:** for even p the better upper bound P(p) <= ceil((p+2)/4) follows from extrapolation of the explicit midpoint rule, Ketcheson-bin Waheed 2014; `realization/parallel/LITERATURE.md`, checked in `realization/checks/literature_a/CHECK.md`; so P(6) = 2 was already known from a 10-stage method, and the 7-stage example below adds that S(6) = 7 is reached at depth 6); (3) Runge-Kutta-Nystrom methods; (4) rank vs border rank (stage count Theta(p^{3/2}) but border count p, as for Waring rank of tangent points); (5) the caterpillar trees (linear problems) span a Hopf subalgebra of the Connes-Kreimer Hopf algebra, and tJ - Jt = J^2 is the weight-0 Rota-Baxter identity with one argument 1. Mostly reformulations; no known question of those fields is answered.
    Found by a checker (numerical): **explicit 7-stage tableaux of classical order 6 with depth 6** (levels 0,1,2,3,4,4,5; two processors), `realization/checks/connections_b/classical_p6_s7_depth6_1_1_1_2_1.txt` (50 digits). The supervisor tested it with `series_test_own.py` and `forest_random.py`: all trees through order 6 hold to about 1e-47, order 7 fails; depth 6. This refutes the survey's first claim that depth 6 needs 8 stages at order 6. Not checked against the literature on parallel RK (Norsett-Simonsen 1989, Iserles-Norsett 1990, Jackson-Norsett 1995 are unread), so it may be known.
    Checked twice, separately (`realization/checks/connections_a/CHECK.md`, line by line; `realization/checks/connections_b/CHECK.md`, from the statements); the note was revised after both checks (its Section 10 lists the changes). Not peer reviewed.
169. **Parallel explicit RK methods (2026-12-09, numerical): orders 7 and 8 run in p sequential steps on 2 processors.** P(p) = least number of processors with which an explicit method of classical order p can be evaluated in p sequential steps (the least possible depth). Found: 9-stage methods of order 7 with depth 7 on 2 processors (9 = S(7), the least number of stages for order 7 without the depth constraint), and methods of order 8 with depth 8 on 2 processors with 15 and with 13 stages (11 = S(8) is the lower bound; 11 stages at depth 8 on 2 processors were not found in about 7000 starts). So P(7) = P(8) = 2 numerically; the best upper bound from the literature read was 3 at order 8 (midpoint extrapolation, item 168) and 4 at order 7. 16 tableaux with 77 digits in `realization/parallel/methods/`; the 9-stage ones and the 13-stage one are ill-conditioned (smallest nonzero singular value of the Jacobian about 1e-9). Not checked against the literature beyond `realization/parallel/LITERATURE.md` (unread: van der Houwen-Sommeijer 1991, Skeel-Tam 1992, Burrage 1995). `realization/parallel/NOTES.md`.
    Checked twice: the supervisor ran both project testers (all trees through order p hold to about 1e-73, order p+1 fails) and recomputed the depths; `realization/checks/parallel_a/CHECK.md` did the same with its own tree code at 150 digits, found schedules on 2 processors by exhaustive search, and confirmed depths for zero thresholds 1e-60 to 1e-20. No existence proofs. Not peer reviewed.
170. **Order 32: explicit methods with 118 stages (2026-12-10, numerical)**, all rooted trees; the first method of order 32 in the project (before: order 31 with 107 stages, item 162). The lower bound is 78 (item 161). 110 digits, largest coefficients 1.4e35 and 1.0e37, weights up to 1.2e10. `realization/moderate/explicit32/methods/erk32_118_a.txt`, `erk32_118_b.txt`; construction and searches in `realization/moderate/explicit32/NOTES.md`.
    Construction: a new first part with K = 15 (dense order 16 in 64 stages, all 376,464 trees through order 16 tested; seeded from the 36-stage order-17 methods of `one_more/order17b`) and a second part with the word TEPt (as at order 31), 58+15+45 = 118 stages. First zero after about 4 hours (14,447 s on one process). Order 32 with 113 or 114 stages (first part K = 14) and order 33 were searched without success; this proves nothing.
    Checked twice: the search agent ran both project testers (`forest_random.py` seed 11; `series_test_own.py` systems 1-3); the supervisor reran them on the committed files with seed 23 and systems 4-6: conditions of all rooted trees through order 32 hold to 3e-72 (both methods), power series on three random nonlinear systems agree to 1.4e-44 or better; order 33 fails (2.6e-14 and 3.5e-15 relative in the tree test, about 1e4 in the series test). The existence of an exact method is not proved. Not peer reviewed.
171. **Effective order: explicit methods with fewer stages than classical order (2026-12-10, numerical)**. Effective order p in Butcher's sense (the method is conjugate in the Butcher group to one of order p). Methods found and refined to high precision: (p, s) = (6, 6), (7, 8), (8, 10), (9, 12), and for linear problems (7, 7), (8, 9), (9, 12); classical order needs 7, 9, 11, 13 stages at p = 6..9. So S_eff(6) = 6, S_eff(7) <= 8, S_eff(8) <= 10, S_eff(9) <= 12 [N]; the only lower bound proved is S_eff(p) >= p. 7 stages at p = 7, 9 at p = 8 and 11 at p = 9 were searched without success (this proves nothing). Structure [P]: the D(1)-type tree relations define a subgroup H of the Butcher group; for a method of effective order p, alpha is in H_{p-1} iff its conjugating character beta is in H_{p-2}; inside H the number of conditions through order p is T_p - T_{p-1} + 1 instead of T_p + 1 (T_n = number of rooted trees with n vertices), which explains the observed solution dimensions at (6, 6) and (7, 7). All methods found at p >= 7 satisfy D(1) [N]; at (6, 6) half do not. `realization/effective_order/NOTES.md`, `methods/` (96 files).
    Checked twice, independently (`realization/checks/effective_order_a/`, `effective_order_b/`): all 96 method files verified in high precision with each checker's own code (exact effective order p, failing at p+1); the Section 2 proofs correct, with one gap closed by checker b (`L_n` maps h_{n-1} into V_n) and rank L_n = T_{n-1} proved for all n >= 3; corrections applied (c_6 values at (6, 6), one (9, 13) method has the K = 4 pattern, notation). Not peer reviewed.
172. **The D(1..n) subgroups S_n and effective order inside them (2026-12-10)** [P, X]. S_n = characters with D^k(v) = k chi([v, .^(k-1)]) + chi(v o .^k) - chi(.)^k chi(v) = 0 for k <= n and all trees v. S_n is a subgroup of the Butcher group containing the exact flows; **this is known**: Butcher (1972, Math. Comp. 26, Section 7, (7.23), Theorem 7.17), where S_n = L^(n+1), with the product formula in its proof. New here: the dimension of S_n per order (s_M = T_M - (T_(M-1) + ... + T_(M-min(n,M-1)))), every chi in S_n agrees with the exact flow through order min(n+1, 4) (sharp; B(k+1) is the case v = . of D(k)); for a method of effective order p, alpha satisfies the S_n relations through order p iff its conjugating character beta does through order p-1, and inside S_n effective order p is 1 + s_p conditions; dropping the B relations breaks closure. **Butcher (2016), Theorem 387G (D(xi) is normal) is false for every xi >= 1, and Theorem 387E (C(xi) is normal) for every xi >= 2**: e.g. g = explicit Euler, g e g^(-1) is not in D(1); Butcher (1972) claims only that these sets are subgroups. `realization/effective_order/subgroup_BD/NOTES.md`.
    Checked twice, independently (`realization/checks/subgroup_BD_a/` line by line, `subgroup_BD_b/` from the statements, each with its own code, exact rational tests through orders 8-10): no mathematical error; corrections applied (credit to Butcher 1972, 387G/387E for all xi, "isomorphic to affine space", a count 3 of 4). Not peer reviewed.
173. **Seven more stages per two degrees from k = 37 on, and better lower bounds from order 48 on (2026-12-10)** [P, X]. Combining six earlier checked lemmas (growth10 Lemmas 4, 5, 6 and 6', growth11 Lemma 3, the "last beta after last alpha" rule, step_two Lemma 4 (a), growth12 Section 3 (b)) in the event-model count of `superlinear/step_two` gives N(2,4) = 18, N(3,3) = 28, N(3,2) = 21, N(4,2) = 36 (before 23, 32, 25, 41), so d_(k+2) >= d_k + 7 for k >= 37 with 2(k+1) <= p, and an average of at least 3.5 per degree from k = 29 on. Lower bounds rise at 44 orders: 135, 140, 143, 147, 150, 154, 157, 161, 164 at orders 48 to 56, and every order from 66 to 100 (258 at 80, 349 at 100); `figures/lower_bounds.txt` updated. No new lemma; the small K0 of FUTURE_TASKS is still open. `realization/growth13/NOTES.md`, `count13.py`, `bounds13.py`.
    Checked twice: `realization/checks/growth13_a/` (each rule's source proof read for its hypotheses, three re-proved; independent count and minimization) and `growth13_b/` (own count and stage-bound program written before reading the author's; all ten N values and all 44 changed orders reproduced). Corrections applied: a hidden cap of 99 rows in `count13.py` (affected only values >= 136, never used), a control label, two sentences of the notes (one false remark about which pairs suffice for 3.5 per degree). Not peer reviewed.
174. **Order 28: the 89-stage explicit method exists (2026-12-11)** [P, I], with real algebraic coefficients, within 4.8e-80 (relative to max(1, |a_ij|)) of the numerical method `realization/moderate/explicit8/methods/erk28_89_a.txt` (FINDINGS 134); five fewer stages than the exact method of item 123 (94). Its order is exactly 28: 29 b c^28 - 1 = -1.83340889000e-11 (radius 2.5e-23). The lower bound is 66 (item 163). The numerical record at order 28 is 88 stages (item 156); its exact version is not proved (the marks of its first part are not enclosed tightly enough). `realization/certify28/NOTES.md`, `cert2.py`, `pred28.py`, `run.sh`.
    Proof: the 47-stage first part (dense order 14, marks at stages 1, 32, 43-47) is ChatGPT's predictor certificate `cgpt/certify-28-30/predict.py 29`, rerun and tightened (Krawczyk on a box of radius 1e-400) from the checked enclosure of the order-16 seed (item 137). The 42-stage second part is a Krawczyk test (FLINT ball arithmetic, 2000 bits) on its full Lemma-A system: 155 equations (132 stage conditions minus 4 left out by a new Lemma D, plus 27 chain conditions) in 155 unknowns, 95 further coordinates fixed at decimal rationals, uniformly over the enclosed marks; then Lemma A of BUILD and Theorem E (n = 14, e = 12, g = 7, I = 8) give the join. Lemma D (proved by hand): if f J kills U(o-1), then f((s-y) J g) = 0 for g in U(o-2), so dim U(o-2) of the multiplication conditions follow from the others when a certified minor is nonzero. Control: the same program at order 26 with 76 stages (item 158) passes and leaves out exactly the four equations proved dependent by hand there. 16 of 16 perturbed inputs are rejected. Numerical tests on the 150-digit tableau: all rooted trees of orders 1-28 to 1.5e-119 (random elements of their spans), power series on three systems to 2e-65; order 29 fails.
    Checked twice, independently: `realization/checks/certify28_a/` (first part: ChatGPT's certificate read and found correct; the same first part certified with the checker's own 310-equation Krawczyk formulation; all 53,272 rooted trees with at most 14 vertices enclosed one by one) and `realization/checks/certify28_b/` (second part: Lemma D, the equations, the Krawczyk step, the sufficiency argument and the join read; an independent formulation with the checker's own code passes on two different slices; all trees with at most 13 vertices enclosed, and through order 28 by spans, whose completeness rests on numerical rank decisions). Both found that the first part's values were written with 420 digits against much smaller radii, and that decimal parsing dropped its rounding error, so the balls used did not contain the true values; with corrected inputs the certificate passes unchanged. Corrected in `pred28.py`, `cert2.py` and rerun (same numbers); the supervisor checked that the checker's own first part lies inside every corrected ball. Not peer reviewed.
175. **Effective order 9: an 11-stage method for linear problems, and 54 new methods (2026-12-11, numerical)** [N, P]. S_eff^lin(9) <= 11 (was 12, item 171): `realization/effective_order/methods/s11_p9_eff_vpcat_p9s11r20_1.txt` has effective order exactly 9 on the caterpillar (linear-problem) trees (residual 2.4e-58 through order 9 after refitting beta, 0.37 at order 10), D(1), c_11 = 1, nodes distinct (smallest gap 0.0065), largest coefficient 9.8; its classical order is 4. A 150-digit refinement step lowered its residual from 7e-103 to 1.5e-149, strong evidence of an exact solution nearby (not an interval proof). 53 more methods of effective order 9 (33 with 12 stages for all trees, 10 with 12 stages for linear problems, 10 with 13 stages, one of which has an unused stage), all with D(1). Proved: the effective-order conditions can be written g alpha = e g with g = beta^(-1), linear in b, with 19 g-unknowns in the D(1) case at p = 7 (`eff2/gen_gform.py`); on chain trees [[...[v]...]] with |v| <= m, effective order imposes nothing beyond order m except the stability function, so Butcher's proof that s >= p for classical order (Theorem 324B, which uses only such trees with |v| <= 5) cannot carry over to effective order (shown with 7-, 8- and 9-stage methods of effective order 5 with exact stability polynomial [N]; [H] for p >= 10); the cut-word framework of `superlinear/PROOF.md` uses only caterpillar conditions, so it cannot prove S_eff(7) >= 8 because a 7-stage method of effective order 7 for linear problems exists [N]. No proof of S_eff(7) >= 8: the exact (7,7) D(1) system in the new form was killed at its 32 GB cap (rerun list in FUTURE_TASKS). `realization/effective_order/NOTES2.md`, `eff2/`.
    Checked twice, independently (`realization/checks/effective_order2_a/` line by line with own code; `effective_order2_b/` with its own verifier written from the definition): all 54 methods confirmed (effective order exactly 9 to <= 2e-90, D(1), c_s = 1), the g-form and the chain-tree counts reproduced exactly (p <= 10), the generator's equations vanish at known methods. Corrections applied: a module name that broke imports, two wording errors in the chain-tree proof, summary numbers of node gaps, the status of the killed msolve run. Not peer reviewed.
176. **Exact distinct-node plays of the one-end game: d_7 <= 10 and d_8 <= 13 over Q, d_9 <= 16 and d_10 <= 20 over real quadratic fields (2026-12-11)** [X]. The game is that of `realization/growth_measure/NOTES.md` Section 1 (U_j subspaces of the polynomials of degree <= j; a stage with node x and order H is a functional killing W_x(H) = J U_(H-1) + (t-x) U_(H-1) but not U_H; all nodes distinct; d_j = stages of order < j). An 18-stage play with rational distinct nodes reaches U_7 = 0 with d = (0,0,1,2,4,6,8,10); its stages 10 and 12 use special nodes (3 and -4121580/94371593), where the generic slack is 0. A 22-stage rational play gives d_8 = 13; 31- and 26-stage plays over real quadratic fields give d_10 = 20 and d_9 = 16. These turn the plays found modulo primes (`realization/relaxed_games/`, unchecked) into exact upper bounds. For ends of tableaux the proved distinct-node bound d_7 >= 10 is thus attained by the game's rules; that the bound also holds for every game play is not shown (searches modulo 11 and 13 found no play with d_4 <= 3 or d_5 <= 5). Construction: the special node of stage 12 cuts levels [6,7] only on a codimension-one condition on the state after stage 10, not on the choice at stage 11, which is why an earlier attempt that fixed stages 1-10 failed. `realization/lift_play7/NOTES.md`, `play_best.json`, `play10_s3.json`.
    Checked twice, independently (`realization/checks/lift_play7_a/` with a fourth verifier based on exact rank tests and a reproduction of every stored play from the author's code; `realization/checks/lift_play7_b/` with its own verifier written from the definition, over Q with two arithmetic libraries and over the quadratic field by hand, plus negative tests): all plays valid, special stages confirmed. Corrections applied: the design of stages 8-10 is a necessary condition with three uncovered cases, a breakdown of failed runs, exceptions to a partner statement, the scope of earlier searches. Not peer reviewed.
177. **Computer search on the one-end problem with repeated nodes (2026-12-11)** [M, X, P]. Exact row model of the one-end problem (`realization/growth_measure/NOTES.md`) with chains of stages sharing a node, special nodes (roots of a rank-drop polynomial) and layer moves; every stage checked by Lemma A. Least stage counts N(k) found (the number of stages of an admissible system with U_k = 0), modulo P = 2147483579 [M]: 8, 11, 14, 17, 21, 25, 29, 34, 39 at k = 4..12 and 50, 61, 73, 87, 114 at k = 14, 16, 18, 20, 24, against 77, 89, 99 for the pipeline construction at k = 16, 18, 20. Exact [X]: over Q at k = 4..11 (8, 11, 14, 18, 22, 26, 31, 36 stages, the last ones in a rational mode) and over real cubic fields at k = 7 (17 stages) and k = 8 (21). d_4 >= 3 holds for every admissible system [P, checker A], so N(4) = 8 exactly; the bounds d_k >= 5, 7, 9, 11 are proved for tableaux only, so N(5..7) = 11, 14, 17 are conditional. For k <= 12 the counts fit N(k) = k + 1 + sum_(j<k) ceil(j/3) [H]; the macro searches beat that formula from k = 16 on. Joining two systems gives, for linear problems and modulo P only, ordinary tableaux with 111 stages at order 32 (below the 118-stage method of all orders), 122 (34), 133 (35), 134 (36), 146 (38), 160 (40; 184 for the joined pipeline in `stage_bounds.md`), 175 (42), 228 (50); these need real nodes in characteristic 0 and nonzero weights before they count. Added after the checks and not checked: mac29 = 154 stages at k = 29, and S_lin(60) <= 308 as a system with weights z. `realization/game_search/NOTES.md`, `res/`.
    Checked twice, independently (`realization/checks/game_search_a/`: legality proof line by line, own verifier in python-flint, exact replays over the number fields; `realization/checks/game_search_b/`: own verifier from the definitions, own joining code that built every joined tableau, own beam search). Corrections applied: a wrong per-order list, the missed improvement at order 32, "iff" to "if" for layer moves, labels, conditional lower bounds, a note that the stored results for k = 4..10 came from older code. Not peer reviewed.
