# Literature on parallel and block RK methods, part 3: Cash, Rosser, Sommeijer, Rauber-Runger, van der Veen et al.

**Checked once (`../checks/parallel_lit3_a/CHECK.md`); corrections applied** (marked "[corrected, check A]").

Date: 2026-12-11. Research agent for the realization supervisor.
Continues `LITERATURE.md` (Norsett-Simonsen 1989, Iserles-Norsett 1990, Jackson-Norsett 1995, Kiehl 1995), which is not
edited here.

**Labels.** [Q] stated in the paper, at the printed page given; [H] my interpretation or a consequence I drew;
[X] my own exact-rational check (script in Appendix A, run in under 10 s on the laptop).

**Notation** (as in `NOTES2.md` and `extrap_picard/NOTES.md`). An explicit RK method (A, b) with s stages. The *level*
of a stage is the length of the longest dependency chain ending at it (stage 1 has level 0); the *depth* is 1 + the
largest level (the number of sequential f-evaluations). P(p) = least number of processors (largest number of stages on
one level, after rescheduling) over explicit methods of classical order p with depth p. S_dep(p) = least number of
stages at depth p. A *block method* advances N steps of size h at once, giving approximations at x_n + h, ..., x_n + Nh;
H = Nh is the *macro-step*. A *PIRK* method (parallel-iterated RK) is fixed-point iteration of an implicit s-stage
corrector (A*, b*) for m sweeps from the predictor Y^(0) = y_n (all stages), written as one explicit tableau.

## 0. Summary

1. **Nothing in these papers changes our bounds on P(p) or S_dep(p), and none contains the odd-step or the truncated
   GBS construction, or any extrapolation in h used as a fixed explicit parallel method** [H, from a full reading of
   the four main papers and the four added ones, of the Bellen and Nevanlinna chapters of LNM 1386, and of Remark 4.2
   of its Baiocchi chapter;
   searched also for "extrapol", "Gragg", "midpoint", "Bulirsch", "Richardson"]. Two places come near it and do not
   bear on P(p) [corrected, check A]: (a) Baiocchi, LNM 1386, Remark 4.2, pp. 20-21 [Q]: Richardson extrapolation
   with steps k and k/2 is "very poorly adapted to parallel computations"; instead solve a linear problem with two
   theta-methods (theta_1, theta_2 > 1/2) at the same step k on two processors and combine
   ((2 theta_2 - 1) U_{k,theta_1} - (2 theta_1 - 1) U_{k,theta_2}) / (2 (theta_2 - theta_1)) to get O(k^2) accuracy
   (linear problems, implicit methods, order 2); (b) Rauber-Runger 1994, pp. 2 and 24 [Q], call extrapolation and
   iterated RK methods "the most promising methods for a parallel execution" and cite implementations, but construct
   or analyze no extrapolation method. The priority statements of FINDINGS 201 and 204 are unaffected by these
   papers.
2. **Block methods (Cash 1983, Cash 1985, Rosser 1967) are explicit RK methods over the macro-step H in our sense**,
   with extra weight vectors for the internal points. So "order <= depth" (Iserles-Norsett Theorem 1) applies to the
   macro-step, and they give no way around our depth counting [H]. Their aim is fewer f-evaluations per small step
   and error estimation, not parallelism. The methods given in full (Cash; Rosser N = 2, 4) have orders <= 6; Rosser
   supplies formulas up to N = 8, "which permits going to a tenth order Runge-Kutta" (p. 429) [corrected, check A].
   In our counting they are poor (Sections 1-3).
3. **Milne's "Method IV" as presented by Rosser (1967) is a Jacobi/Picard iteration on 4 equispaced nodes**: every sweep
   evaluates f at the 4 nodes independently, so it is a parallel method with order = depth up to the quadrature
   order. Checked exactly [X]: with R sweeps the tableau has order min(R+1, 6), depth R+1, 4 stages per level;
   order 6 needs 21 stages on 4 processors. This anticipates (1953 in Milne's book, 1967 in Rosser) the
   fixed-node Picard family that `extrap_picard/NOTES.md` Section 4 already treats (order 6 with m = 4 equispaced
   nodes there too); it is worse than GBS (P(6) = 2) [H].
4. **PIRK methods** (Sommeijer 1993, Rauber-Runger 1994/1999) give order min(p*, m+1) with s processors and depth
   m+1 [Q]; with Gauss correctors s = p/2 processors, which is the ceil(p/2) bound already in `README.md` and
   `LITERATURE.md`. Rauber-Runger's examples (correctors and counts [Q, 1999 p. 373]; processor counts my reading,
   one processor group per corrector stage [H]): order 5 on 3 processors (Radau IA), order 6 on 4 (Lobatto IIIA),
   order 8 on 5 (Lobatto IIIC) [corrected, check A: label]. All worse than GBS for p >= 5 [H].
5. **Step-parallel iteration** (Bellen 1989, van der Veen-de Swart-van der Houwen 1995) parallelizes across time steps
   of an implicit corrector; it is not a fixed explicit RK method of fixed depth, and the papers study convergence,
   not order versus depth [H].
6. **Lower bounds:** the only bounds in these papers are depth >= order (Iserles-Norsett Theorem 1; Sommeijer p. 155
   calls "effective stages = order" "an optimal result", citing it) and
   two order barriers for restricted classes that do not apply to our problem: Cash 1985, pp. 399-400 (no 8-stage
   order-6 formula at n+2 that contains RKF45 and satisfies Butcher's simplifying assumptions) and Iserles-Norsett
   1990 Theorem 2 (perturbed collocation with zero blocks). No lower bound on processors [H].
7. **Nothing promising for p = 0 mod 4** (open questions: P(8) = 2 numerically [N, FINDINGS 169, 179], exactly
   2 <= P(8) <= 3; P(12) <= 4 exactly (GBS), conjectured 3 [H, FINDINGS 179]) [corrected, check A]: no construction in
   these papers reaches order 8 on fewer than 4 processors at depth 8 [H]. No test was run beyond the checks of item 3
   and Appendix A.

## 1. J. R. Cash, Block Runge-Kutta methods ... Part I: the nonstiff case (1983)

J. R. Cash, *Block Runge-Kutta methods for the numerical integration of initial value problems in ordinary
differential equations. Part I. The nonstiff case*, Math. Comp. 40 (1983), no. 161, 175-191 (from the PDF;
doi:10.1090/S0025-5718-1983-0679439-3, from the file name).

- [Q, p. 175] Aim: block formulas of order p that integrate p steps forward with built-in error estimates at each
  step; equivalently, "pth order explicit Runge-Kutta methods integrating forward over a single step H = ph" with
  accurate solutions at the p-1 internal nodes. Built on Bond's 1979 thesis; compared with Rosser 1967 and Sarafyan,
  whose block formulas are less accurate at internal points (p. 176).
- [Q, pp. 177-179] "Equi-distribution of error" (EDE): the principal error at x_{n+i} should be i times that at
  x_{n+1}; motivated by efficiency and reliability, not by parallelism. Coefficients are given for the step H.
- [Q, pp. 181-183] Formulas: order 1 (Euler); order 2 with 3 stages (three variants: EDE, maximal real stability,
  maximal imaginary stability, (2.9)); order 3 with 6 stages (2.10), some coefficients as 10-digit decimals; order 4
  with 12 stages (2.11), many decimal coefficients. "Formulae (2.9), (2.10), (2.11) achieve order 2, 3, 4,
  respectively, but require only 1.5, 2, 3 function evaluations per step" (p. 183). The rows below the dashed lines
  in the tableaux are the weights for the internal points, not stages [H, checked against the explicit
  formulas on p. 181].
- [X] (2.9), EDE variant, as an RK method over H = 2h: order exactly 2, depth 3. (2.10) over H = 3h: order-3
  conditions hold to 8e-11 with the printed decimals, order-4 conditions fail (max defect 3e-3); levels 0,1,2,2,3,4,
  so depth 5 for order 3.
- [H] In our counting these are sequential low-order methods (order 4 with 12 stages). There is no parallelism, no
  depth or processor discussion, no lower bound. Part II (stiff case) is not in `literature/` and, judging from the
  abstract and p. 176, concerns DIRK block formulas; not needed.

## 2. J. R. Cash, Block embedded explicit Runge-Kutta methods (1985)

J. R. Cash, *Block embedded explicit Runge-Kutta methods*, Comp. & Maths. with Appls. 11 (1985), no. 4, 395-409
(citation from the first page of the PDF; doi:10.1016/0898-1221(85)90061-6, from the PII in the PDF metadata).
Received September 1984. The citation in the task (Comput. Math. Appl., 1985) is right.

- [Q, pp. 395-397] "BERK" formulas: a pth-order block formula gives pth-order approximations at several step points;
  the block size v = 2 is chosen after experiments (p. 397). The derivation rescales the step from 2h to h and uses
  Butcher's conditions.
- [Q, pp. 397-401] Main formula, BERK 5(4) with v = 2: RKF45 (Fehlberg's 6 stages) at x_{n+1} and a 6(4) pair at
  x_{n+2} with 9 stages in total (formula (2.8), p. 401, decimal coefficients). Under Butcher's simplifying
  assumptions (2.6) and with the RKF45 stages fixed, s = 7 "is not possible" and s = 8 is shown impossible by a sketched
  elimination (pp. 399-400).
- [Q, pp. 405-407] Low-order BERK formulas: a BERK 4(3) pair (order 4 at n+1, order 5 at n+2, embedded order-3
  formulas at both points) and a 2(1) pair. The order-5 formula at n+2 (6 stages) is the n+2 member of the 4(3) pair
  [corrected, check A]. It comes from (4.1), a family with two parameters lambda and mu (p. 405); lambda mu = 7/175
  maximizes the stability interval, and mu = 1/8 is chosen "arbitrarily", giving the formula on p. 406. On p. 405 Cash
  says that the fifth-order formula of Lawson, quoted exactly in Lambert's book, is itself incorrect, having order 2
  only (the error is in Lawson's original, not a misprint in Lambert) [corrected, check A], and that Butcher's
  fifth-order formula in the 1971 Dundee proceedings contains typing errors.
- [X] The order-5 formula at n+2 on p. 406 (rational, normalized to the step 2h): order exactly 5 (all 17 conditions
  hold, all 20 of order 6 fail), depth 6 (one stage per level). In (2.8) the stages 7, 8, 9 each use the previous
  one (a76, a87, a98 nonzero, p. 401) and RKF45 itself has depth 6, so the 9-stage order-6 formula has depth 9 [H,
  read from the printed sparsity; confirmed by checker A, who found order 6 to 3.3e-11 with the printed decimals and
  levels 0..8 [N]].
- [H] No parallelism, no bearing on P(p) or S_dep(p). The s = 8 nonexistence is for a constrained class (RKF45 prefix,
  simplifying assumptions), so it says nothing about S(6) = 7.

## 3. J. B. Rosser, A Runge-Kutta for all seasons (1967)

J. Barkley Rosser, *A Runge-Kutta for all seasons*, SIAM Review 9 (1967), no. 3, 417-452 (from the PDF; retiring
President's address, SIAM 1966 National Meeting; doi:10.1137/1009069 from the file name).

- [Q, pp. 417-418] Proposal: proceed in blocks of N steps; each function evaluation serves all N points, so fewer
  evaluations per step are needed; self-starting like RK.
- [Q, pp. 421-423] Milne's "Method IV" (Milne 1953, pp. 44-46), N = 4: start Y_{m,0} = y0 + m h f(x0, y0), m = 1..4;
  then iterate Y_{m,r+1} = y0 + (closed Newton-Cotes-type quadrature of Y'_{m,r} = f(x_m, Y_{m,r}) over nodes 0..4),
  formulas (3.6)-(3.9). Y_{m,r} agrees with y_m to r+2 terms of the Taylor series for r <= 4, and Y_{4,5} to 7 terms,
  "a sixth order Runge-Kutta" (p. 423); beyond that the iteration only reduces the higher error terms.
- [X] Written as one explicit tableau over H = 4h, Method IV with R sweeps has order min(R+1, 6), depth R+1 and
  4 stages per level (1 + 4R stages): R = 5 gives order 6, depth 6, 21 stages on 4 processors; R = 6 gives order 6
  only. So each sweep is fully parallel (Jacobi), and the order rises by one per level until the quadrature order
  is reached. This is Picard iteration with a fixed equispaced node set, the family of `extrap_picard/NOTES.md`
  Section 4 (there: equispaced m = 1..4 nodes give orders 2, 4, 4, 6, matching Rosser's rule below) [H].
- [Q, pp. 426-427] Rosser replaces the Jacobi sweep by Gauss-Seidel (each new value used at once), which converges
  faster but removes the parallelism within a sweep [H]. Nobody in the paper mentions parallel computers.
- [Q, p. 429] "If N = 1, a second order Runge-Kutta will result. If N = 2r or 2r + 1, a Runge-Kutta of order 2r + 2
  will result" (formulas supplied up to N = 8, order 10).
- [Q, pp. 430-432] Rosser's own scheme "curtails" the early iterations: alternate an extrapolation to a new node with
  closed-formula corrections, so that for even N one uses N(N+3)/2 evaluations per block to get order N+2 (14 for
  N = 4, against 20 for Milne). [X] For N = 2 (formulas (7.2)-(7.13), with f(x0, y0) as stage 1): 6 stages, order
  exactly 4, levels 0,1,2,3,4,4, so depth 5 for order 4. [H] The scheme is essentially sequential (one new stage
  per level except at the last level) [corrected, check A: label].
- [Q, pp. 435-436] A variant uses f_y (Jacobian evaluations): "a sixth order Runge-Kutta with an average of 5/4
  function evaluations and 1/2 a derivative evaluation per step"; this is not an RK method in our sense.
- [Q, pp. 427-428] Stability on y' = delta y: Y_m = y0 P_m(w)/Q(w) with w = h delta; each Y_{m,r} is the first r+2
  terms of the power series of that rational function.
- [H] Relevance: (a) the block idea is an RK method over H, so no escape from depth >= order; (b) the Jacobi form of
  Milne's method is an early (1953/1967) explicit parallel method with order = depth, on N processors, with N about
  p - 2 for equispaced nodes; it does not compete with extrapolation (ceil(p/4) processors) or PIRK with Gauss
  correctors (p/2); (c) nothing about extrapolation in h, so nothing anticipating FINDINGS 201 or 204.

## 4. B. P. Sommeijer, Parallel-iterated Runge-Kutta methods for stiff ODEs (1993)

B. P. Sommeijer, *Parallel-iterated Runge-Kutta methods for stiff ordinary differential equations*, J. Comput. Appl.
Math. 45 (1993) 151-168 (from the PDF; received 28 October 1991, revised 11 February 1992).

- [Q, p. 154] Iteration (3.1a): Y^(j) - h D f(Y^(j)) = y_n e + h (A - D) f(Y^(j-1)) with D diagonal, so each sweep is
  s independent implicit relations, one per processor (PDIRK). The result is a DIRK method.
- [Q, p. 155, Theorem 3.1] For D = 0 (explicit iteration) with trivial predictor Y^(0) = y_n e, the method has order
  min{p*, m+1}, p* the corrector's order. It is an explicit RK method with sm + 1 stages after collapsing the s
  identical first-sweep stages; "on a parallel machine ... the effective number of stages equals only m + 1
  (provided that s processors are available)"; "if the number of iterations m <= p* - 1", the number of effective
  stages equals the order (in practice m = p* - 1; for larger m the order stays p*) [corrected, check A],
  "an optimal result" (citing Iserles-Norsett), and the number of processors is minimal with respect to the order
  for Gauss-Legendre correctors. [H] In our terms: depth p on p/2 processors (Gauss, even p), i.e. the ceil(p/2)
  upper bound of `README.md`; the paper does not consider combining or truncating sweeps to save processors.
- [Q, p. 157] Any RK method can serve as corrector, "even an explicit one": iterating a pth-order explicit corrector
  with exactly p iterations and B = D = dI can be made L-stable (p <= 6 or p = 8), but the number of processors equals
  the number of stages of the explicit corrector "and thus is at least p".
- [Q, pp. 157-158, Tables 3.1-3.2] Unconditionally stable PDIRK methods (implicit): Gauss or Radau IIA correctors,
  orders up to 10 with p - 1, p or p + 1 effective stages. Speedups on a 4-processor Alliant FX/4: about 2.8 for the
  fixed-iteration code PDIRK (Section 3.1.3, p. 159) and about 3.7 for the convergence-driven code PSODE (Section
  3.2.1, p. 165); 2.5-3.7 for both in the conclusions (p. 166) [corrected, check A].
- [H] Implicit methods are outside our question; the explicit part restates known PIRK facts. No lower bound on
  processors. Reference [18] of the paper, Jackson-Norsett "Part II: RK predictor-corrector formulas", was "in
  preparation"; the related published analysis appears to be Jackson-Kvaerno-Norsett 1996 (see "Papers to request").

## 5. Additions requested during the task

### 5.1 A. Iserles, S. P. Norsett, On the theory of parallel Runge-Kutta methods (1990): what LITERATURE.md misses

IMA J. Numer. Anal. 10 (1990) 463-488 (from the PDF; received 19 September 1988, revised 15 May 1989). Sections 1-2
(digraphs, {nu, mu, sigma}-implementations, Theorem 1, the Butcher order-5 example and its misprint) are in
`LITERATURE.md` Section 2. Additional points:

- [Q, pp. 470-475, Theorem 2, p. 474] For methods "equivalent to perturbed collocation with distinct nodes and such
  that deg pi_l = l", a zero block a_{k,l} = 0 (k = 1..r, l = q+1..m) forces p <= 2(q+1) when r >= 2 and
  q <= 2(r-1), or when r = q = 1 and a_11 != 0. [H] For an explicit method with distinct nodes one can take
  q = r - 1 for any r >= 2, which would give p <= 2r, i.e. p <= 4; so the hypotheses (bounded collocation
  derivatives, deg pi_l = l) exclude all explicit methods of order >= 5, and the theorem says nothing about P(p).
  The authors themselves call the restriction "very severe" (p. 475) and switch to tree-based analysis.
- [Q, pp. 474-475] Definitions of type I (block diagonal: nu independent mu-stage methods combined by weights) and
  type II (block lower triangular with nu-by-nu blocks and diagonal diagonal blocks). "If A is strictly lower
  triangular, then a method of type II has a {nu, mu, 0} implementation" (p. 475). [H] Type II with zero diagonal
  blocks is exactly our "nu stages per level" layout, but with a full first level of nu stages at c = 0 (which in an
  explicit method are all equal to f(y_n)); the paper studies only the diagonally implicit case (Section 5, p. 482:
  0-implicit methods are set aside because of Theorem 1).
- [Q, Section 4, pp. 478-482] Type I methods built from 2-stage implicit internal methods of order 3, combined with
  weights rho_k: order 5 is "unattainable, regardless of the value of nu" (p. 480); order 4 with L-stability is
  possible (nu = 2; L-stable examples on p. 481) [corrected, check A: pages]. [H] A barrier for linear combinations of independent implicit methods; not applicable to explicit chains
  that share stage 1 (extrapolation), and not a processor bound.
- [Q, p. 470] "it seems that explicit Runge-Kutta methods are not facilitated much by parallelism at the method
  level". [H] This is a judgment, not a theorem; GBS extrapolation (about p/4 processors) contradicts it for large p.

### 5.2 T. Rauber, G. Runger, Parallel iterated Runge-Kutta methods and applications (report, 1994)

T. Rauber, G. Runger, *Parallel Iterated Runge-Kutta Methods and Applications*, Computer Science Department,
Universitat des Saarlandes, Saarbrucken, dated November 3, 1994; supported by DFG SFB 124, project D4 (from the PDF;
the report number "SFB 124, 10/94" is inferred from the file name `sfb124-94-10.pdf`, not printed in the text layer).
Journal version: Int. J. Supercomput. Appl. 10 (1996), no. 1, 62-90 [Q, reference 7 of Rauber-Runger 1999].

- [Q, pp. 2-4] PIRK in the form of van der Houwen-Sommeijer 1990: predictor mu_l^(0) = f(y_n), m fixed-point sweeps
  of an s-stage implicit corrector, order p = min(p*, m+1); embedded solutions from earlier sweeps for step-size
  control.
- [Q, p. 13 (Section 5) and Section 6.3] Numerical examples: 3-stage Radau corrector of order 5, 4 sweeps.
- [Q, pp. 2 and 24] "The most promising methods for a parallel execution are extrapolation methods and iterated
  Runge-Kutta (RK) methods"; parallel extrapolation is cited (van der Houwen-Sommeijer 1990; the authors' CONPAR'94
  and PARLE'94 implementation papers) but no extrapolation method is constructed or analyzed [corrected, check A].
- [H] The rest is distributed-memory implementation (SPMD, communication models, Intel iPSC/860, Brusselator).
  In our counting: depth m+1 on s processors; nothing new for P(p), no lower bounds.

### 5.3 T. Rauber, G. Runger, Parallel execution of embedded and iterated Runge-Kutta methods (1999)

T. Rauber, G. Runger, *Parallel execution of embedded and iterated Runge-Kutta methods*, Concurrency: Pract. Exper. 11
(1999), no. 7, 367-385 (from the PDF; received 9 February 1998, revised 12 October 1998;
doi:10.1002/(SICI)1096-9128(199906)11:7<367::AID-CPE430>3.0.CO;2-G).

- [Q, p. 373, Fig. 4 and text] PIRK with mu_l^(0) = f(y_n) has order min{r, m+1} and sm + 1 evaluations per step;
  examples: order 5 from 3-stage Radau IA, m = 4, 13 evaluations; order 6 from 4-stage Lobatto IIIA, m = 5, 21
  evaluations; order 8 from 5-stage Lobatto IIIC, m = 7, 36 evaluations; compared with DOPRI5 (7), DVERK (8) and
  DOPRI8 (13 evaluations).
- [Q, p. 373] The sweeps run on s disjoint processor groups, one per corrector stage.
- [H] In our counting: depth = order, processors = s, i.e. 3 at order 5, 4 at order 6, 5 at order 8 (GBS: 2, 2, 3).
  Lobatto IIIA has a first stage equal to y_n, so one processor could be saved there, which they do not discuss.
  The rest is implementation and timing (Intel Paragon, IBM SP2); conclusion: embedded RK with system parallelism is
  usually faster (p. 385). Nothing on P(p), no lower bounds, no extrapolation.

### 5.4 W. A. van der Veen, J. J. B. de Swart, P. J. van der Houwen, Convergence aspects of step-parallel iteration (1995)

W. A. van der Veen, J. J. B. de Swart, P. J. van der Houwen, *Convergence aspects of step-parallel iteration of
Runge-Kutta methods*, Appl. Numer. Math. 18 (1995) 397-411 (from the PDF; received 19 September 1994).

- [Q, pp. 398-399] Iteration (2.2) of an implicit corrector (Radau IIA type) carried out concurrently at N step points:
  Y_n^(j) uses Y_{n-1}^(j+j*-1) and Y_n^(j-1); sequential cost N_seq = m + (N-1) j* corrections; B = 0 gives
  PIRKAS (fixed point), B = D diagonal gives PDIRKAS. The authors' earlier experiments showed that "j* is at best 2
  or 3" (p. 399) [corrected, check A: location].
- [Q, pp. 400-407] Convergence analysis on y' = lambda y via epsilon-pseudospectra (Theorem 3.3), stiff and nonstiff
  convergence factors bounded in n for j* > 1 (Corollaries 3.5, 3.6), tables of convergence speeds for the 4-stage
  Radau IIA corrector.
- [H] Not about fixed explicit methods of given depth: the number of sweeps is set by a tolerance, and the analysis is
  of convergence, not order. Written as an explicit tableau over a macro-step of N steps, any such scheme is again
  subject to order <= depth, and it needs at least s processors per active step. No bearing on P(p).

## 6. Further chapters of LNM 1386 (Bellen, Gear, Russo, eds., 1989)

The volume (`literature/LNM1386_Bellen_Gear_Russo_1989_proceedings.pdf`) contains eight chapters. Relevant to parallel
ODE methods besides Norsett-Simonsen (pp. 103-117, in `LITERATURE.md`):

- A. Bellen, *Parallelism across the steps for difference and differential equations*, pp. 22-35. [Q, pp. 23-24]
  Picard iteration with quadrature on a mesh gives parallelism across the mesh points, with parallel complexity
  log2 N per sweep; [Q, pp. 25-31] iteration of the whole sequence of steps of a one-step method (Newton or
  Steffensen across the steps), with a speedup model. [H] Parallelism across time steps; not a fixed explicit RK
  method; nothing on P(p).
- O. Nevanlinna, *A note on Picard-Lindelof iteration*, pp. 97-102. [Q] Smoothness of waveform-relaxation iterates
  for linear constant-coefficient systems (Propositions 1-3). [H] Not relevant.
- C. Baiocchi, *Stability in linear abstract differential equations*, the first chapter (ends on p. 21). Remark 4.2, pp. 20-21 [Q]: Richardson
  extrapolation (steps k and k/2) is "very poorly adapted to parallel computations"; instead, with the same step k,
  two processors solve a linear problem with theta-methods theta_1, theta_2 > 1/2, and
  ((2 theta_2 - 1) U_{k,theta_1} - (2 theta_1 - 1) U_{k,theta_2}) / (2 (theta_2 - theta_1)) is O(k^2) accurate.
  [H] A two-processor combination of two solutions, as in extrapolation, but for linear problems, with implicit
  methods and order 2; no bearing on P(p), and not GBS [corrected, check A; Remark 4.2 read on the page].
- The chapters by Di Lena-Trigiante, Gear (DAEs), van der Houwen-Sommeijer-Pontrelli (elliptic iteration) and
  Shampine (tolerance proportionality) are not about parallel RK methods (titles and first pages read; checker A's
  keyword search of the whole volume found only residue-smoothing, predictor and local extrapolation there).

## 7. Comparison with our results

| construction (paper) | order p | depth | processors | stages | ours at that p |
|---|---|---|---|---|---|
| Milne Method IV, Jacobi sweeps, N = 4 (Rosser 1967) | 6 | 6 | 4 | 21 [X] | P(6) = 2 (GBS, 10 stages; S_dep(6) = 7 numerical) |
| Rosser's curtailed block, N = 2 | 4 | 5 | 2 | 6 [X] | RK4: depth 4, 1 processor |
| Cash 1983 (2.10) | 3 | 5 | 2 | 6 [X] | depth 3, 1 processor |
| Cash 1985, order 5 at n+2 | 5 | 6 | 1 | 6 [X] | P(5) = 2 at depth 5 |
| PIRK, Gauss corrector (Sommeijer 1993 Thm 3.1) | 2s | 2s | s | 2s^2 - s + 1 [H, from sm+1 with m = 2s-1] | p = 2s even: GBS gives (p+2)/4 = ceil(p/4) for p = 2 mod 4 and p/4+1 for p = 0 mod 4 [corrected, check A] |
| PIRK, Lobatto IIIC 5-stage (Rauber-Runger 1999) | 8 | 8 | 5 | 36 [Q] | P(8) <= 3 (GBS), = 2 numerical |

[H] For every p >= 5 the constructions in these papers that have depth p use at least as many processors as GBS
extrapolation (Cash 1985's order-5 formula uses one processor but needs depth 6) [corrected, check A], and at p = 8
none uses fewer than 4.

## 8. Papers to request (cited in these papers, not in `literature/`)

None of these is needed for a current claim; listed by expected relevance.

1. K. R. Jackson, A. Kvaerno, S. P. Norsett, *An analysis of the order of Runge-Kutta methods that use an iterative
   scheme to compute their internal stage values*, BIT 36 (1996), no. 4, 713-765, doi:10.1007/BF01733789 (citation
   from a web search result, not from a PDF). Probably the published form of the "Part II: RK predictor-corrector
   formulas" cited as in preparation by Sommeijer (ref. [18]); it may analyze the order of iterated methods with
   general predictors, which could bear on processor counts of PIRK-type methods. Medium-low priority.
2. K. Burrage, *The error behaviour of a general class of predictor-corrector methods*, Appl. Numer. Math. 8 (1991),
   no. 3, 201-216 (as cited by Sommeijer, ref. [4]). Explicit iterated RK; low priority.
3. P. J. van der Houwen, B. P. Sommeijer, W. A. van der Veen, *Parallel iteration across the steps of high order
   Runge-Kutta methods for nonstiff initial value problems*, J. Comput. Appl. Math. (cited as "to appear" by van der
   Veen et al. 1995, ref. [11]; volume and pages not given there). Explicit step-parallel PIRKAS; low priority.
4. Already listed in `LITERATURE.md` and still relevant: van der Houwen-Sommeijer, SIAM J. Sci. Stat. Comput. 12
   (1991) 1000-1028, doi:10.1137/0912054; H. H. Simonsen's thesis (Trondheim, 1990), the one unread source that
   could contain odd-order extrapolation as a parallel method (FINDINGS 204).

## Appendix A. Exact checks (reproduce from the project root, < 10 s)

The tableaux were typed from the page images; `rkx` is `realization/parallel/truncgbs_check/rkx.py` (exact
rationals). Output used above: Cash 1983 (2.9) order 2, depth 3; (2.10) order-3 defects <= 8.3e-11, order-4 defect
3.1e-3, levels 0,1,2,2,3,4; Cash 1985 p. 406 order 5 (17/17, 0/20 at order 6), depth 6; Milne Method IV with
R = 1..6 sweeps: orders 2, 3, 4, 5, 6, 6, depths 2..7, level widths 1, 4, 4, ...; Rosser N = 2: order 4, levels
0,1,2,3,4,4.

```python
import sys
sys.path.insert(0, 'realization/parallel/truncgbs_check')  # run from the project root
from fractions import Fraction as Fr
import rkx
T = rkx.trees_by_order(8)

def report(name, s, A, b, nmax):
    A = {i: {j: v for j, v in r.items() if v != 0} for i, r in A.items()}
    rep = rkx.order_report(s, A, b, T, nmax); lev = rkx.levels(s, A)
    order = 0
    for n in range(1, nmax + 1):
        if rep[n][0] != rep[n][1]: break
        order = n
    print(name, 's =', s, 'order =', order, rep, 'depth =', max(lev) + 1,
          'widths =', [lev.count(L) for L in range(max(lev) + 1)])

def dense(rows):
    return {i: {j: Fr(v) for j, v in enumerate(r) if Fr(v) != 0} for i, r in enumerate(rows)}

# Cash 1983 (2.9), EDE variant, step H = 2h
report('Cash83 (2.9)', 3, dense([[], ['1/2'], [0, 1]]), [Fr(1, 4), Fr(1, 2), Fr(1, 4)], 4)
# Cash 1983 (2.10), step H = 3h; row 6 printed as decimals
a = ['0.9173076923', '-2.807692308', '0.3923076923', '1.073076923', '1.425']
A = dense([[], ['1/3'], ['4/27', '2/27'], [0, '2/3'], ['8/81', '-8/81', '10/27', '2/27'], a])
b = [Fr(35, 504), 0, Fr(39, 112), Fr(23, 48), 0, Fr(13, 126)]
W = rkx.Weights(6, A)
for n in range(1, 5):
    print('Cash83 (2.10) order', n, max(abs(float(sum(x * g for x, g in zip(b, W.G(t))) - Fr(1, rkx.gamma(t))))
                                        for t in T[n]))
print('Cash83 (2.10) levels', rkx.levels(6, A))
# Cash 1985 p. 406, order 5 at n+2, nodes in units of h, normalized to the step 2h
A = dense([[], ['1/4'], [0, '1/2'], [0, '56/175', '84/175'], ['21/16', '-3/2', '-1/2', '35/16'],
           ['-9/2', 5, '15/2', '-60/7', '18/7']])
A = {i: {j: v / 2 for j, v in r.items()} for i, r in A.items()}
b = [Fr(x) / 2 for x in ['1/6', 0, '16/27', '125/378', '288/378', '4/27']]
report('Cash85 order 5 at n+2', 6, A, b, 6)
# Milne Method IV (Rosser (3.2)-(3.9); (3.8) = (A14) times 3), step H = 4h
NC = {1: ([251, 646, -264, 106, -19], Fr(1, 720)), 2: ([29, 124, 24, 4, -1], Fr(1, 90)),
      3: ([27, 102, 72, 42, -3], Fr(1, 80)), 4: ([7, 32, 12, 32, 7], Fr(2, 45))}
W4 = {m: [c * f / 4 for c in cs] for m, (cs, f) in NC.items()}
assert all(sum(W4[m]) == Fr(m, 4) for m in W4)
for R in range(1, 7):
    idx, A, s = {}, {}, 1
    for r in range(R):
        for m in range(1, 5):
            idx[(r, m)] = s
            A[s] = {0: Fr(m, 4)} if r == 0 else {0: W4[m][0], **{idx[(r - 1, k)]: W4[m][k] for k in range(1, 5)}}
            s += 1
    b = [Fr(0)] * s; b[0] = W4[4][0]
    for k in range(1, 5): b[idx[(R - 1, k)]] = W4[4][k]
    report('Milne IV, R = %d' % R, s, A, b, 8)
# Rosser N = 2, (7.2)-(7.13), normalized to H = 2h
A = {1: {0: Fr(1)}, 2: {0: Fr(1, 2), 1: Fr(1, 2)}, 3: {2: Fr(2)},
     4: {0: Fr(5, 12), 2: Fr(8, 12), 3: Fr(-1, 12)}, 5: {0: Fr(1, 3), 2: Fr(4, 3), 3: Fr(1, 3)}}
A = {i: {j: v / 2 for j, v in r.items()} for i, r in A.items()}
report('Rosser N = 2', 6, A, [Fr(x) / 2 for x in [Fr(1, 3), 0, 0, 0, Fr(4, 3), Fr(1, 3)]], 6)
```
