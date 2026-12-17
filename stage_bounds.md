# Known bounds on the minimum number of stages of explicit Runge–Kutta methods

Notation: $s_{\min}(p)$ is the smallest number of stages $s$ for which an explicit
Runge–Kutta method of order $p$ exists. (This is OEIS A187102.)

Compiled 2026-12-02, last updated 2026-12-14 (the latest item cited is FINDINGS 265). Item (†) is supported only by a secondary source; the primary
source could not be accessed.

| order $p$ | lower bound | best known upper bound | status | source of upper bound |
|---|---|---|---|---|
| 1–4 | $p$ | $p$ | exact | classical |
| 5 | 6 | 6 | exact | lower bound: Butcher 1964/1965 (†) |
| 6 | 7 | 7 | exact | lower bound: Butcher 1964/1965 (†) |
| 7 | 9 | 9 | exact | lower bound: Butcher 1965 (†) |
| 8 | 11 | 11 | exact | Curtis 1970; lower bound Butcher 1985 |
| 9 | 13‡¶ | 13 | exact‡¶ | Khashin 2009 (numerical, with filtrated simplifying assumptions); Moenius 2026 (exact algebraic coefficients, preprint, not peer reviewed; order 9 verified exactly here) |
| 10 | 15¶ | 15 | exact¶ | Stepanov 2025 (ETNA 63, analytic derivation). Earlier: 16 (Zhang 2024, numerical), 17 (Hairer 1978; Ono 2003; Feagin 2007), 18 (Curtis 1975) |
| 11 | 17¶ | 17 | exact¶ | Zhang, `RKResearch`, Dec 2026 (AI-generated, not peer reviewed; a real 17-stage tableau with a Lean proof, built and checked with Palomar's comparator here, FINDINGS 31). Before that: 18, 2026-12-04, this project: an EXACT order-11 method with 18 stages (coefficients in the degree-8 field of the Lobatto-7 nodes), all 3047 order conditions verified exactly by two independent scripts (`analysis/certify18/`, `search/solutions/s18_p11_exact_lob18_k156A.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md)); not peer reviewed. Previously 25 (Feagin's order-12 method). Numerical 19- and 18-stage methods: FINDINGS 20, 25 |
| 12 | 19¶ | **19** | exact¶ | this project, 2026-12-08: real algebraic coefficients, existence proved by hand and with ball arithmetic, independently checked (FINDINGS 67), not peer reviewed; stored to 100 digits. Before that: 20 stated by Zhang (§), 22 with rational coefficients (FINDINGS 56). Published: 25, Feagin 2012 (NPSC 20), with embedded order 10 |
| 13 | 22¶ | **22** | exact¶ | this project, 2026-12-08: real algebraic coefficients, existence proved by hand and with ball arithmetic, checked (FINDINGS 71), not peer reviewed; stored to 110 digits. Before that: 23 stated by Zhang (§), 26 with rational coefficients (FINDINGS 56). Published: 35, Feagin's order-14 method (monotonicity, see notes); no method built for order 13 found |
| 14 | 25 | **25** | exact | lower: this project, 2026-12-14, from ChatGPT's case split: no 24-stage method of order 14 over any field of characteristic 0, even for linear problems $y'=M(t)y$; computer-assisted, checked twice (FINDINGS 265, 266, `writeup/order14/`), not peer reviewed. Before that: 24 (¶). Upper: this project, 2026-12-08: real algebraic coefficients, existence proved by hand and with ball arithmetic, checked (FINDINGS 74), not peer reviewed; stored to 110 digits. Before that: 26 stated by Zhang (§), 29 with rational coefficients (FINDINGS 56). Published: 35, Feagin (NPSC 20, 2012; SciML also cites Numer. Algorithms 2009), with embedded order 12 |
| 15 | 27¶ | **28** | open | this project, 2026-12-08: real algebraic coefficients, existence proved by hand and with interval arithmetic, checked (FINDINGS 82), not peer reviewed; stored to 129 digits. Before that: 30 (FINDINGS 68), 31 stated by Zhang (§) |
| 16 | 30¶ | **31** | open | lower: FINDINGS 151. Upper: this project, 2026-12-08: found numerically (FINDINGS 95); existence of a method with real algebraic coefficients proved by ChatGPT with interval arithmetic, checked (FINDINGS 137), not peer reviewed. Before that: 34, stated by Zhang (§) |
| 17 | 33¶ | **35** | open | this project, 2026-12-08: found numerically (FINDINGS 132); existence of methods with real algebraic coefficients proved by ChatGPT with interval arithmetic, checked (FINDINGS 145), not peer reviewed. Stated by Zhang (§): 38 |
| 18 | 36¶ | **39** | open | this project, 2026-12-08: found numerically (FINDINGS 142); existence of a method with real algebraic coefficients proved by ChatGPT with interval arithmetic, checked (FINDINGS 148), not peer reviewed. Before that, exact: 40 (FINDINGS 122). Stated by Zhang (§): 42 |
| 19 | 39¶ | **43** | open | this project, 2026-12-08: found numerically (FINDINGS 144); existence of a method with real algebraic coefficients proved by ChatGPT with interval arithmetic, checked (FINDINGS 149), not peer reviewed. Before that, exact: 44 (FINDINGS 122). Stated by Zhang (§): 46 |
| 20 | 42¶ | **47** | open | this project, 2026-12-08: found numerically (FINDINGS 127); existence of a method with real algebraic coefficients proved by ChatGPT with interval arithmetic, checked (FINDINGS 146), not peer reviewed. Stated by Zhang (§): 51 |
| 21 | 46¶ | **52** | open | this project, 2026-12-08: found numerically (FINDINGS 115); existence of a method with real algebraic coefficients proved by ChatGPT with interval arithmetic, checked (FINDINGS 138), not peer reviewed. Before that, exact: 56 (FINDINGS 85) |
| 22 | 48¶ | **56** | open | this project, 2026-12-08: found numerically (FINDINGS 116); existence of a method with real algebraic coefficients proved by ChatGPT with interval arithmetic, checked (FINDINGS 141), not peer reviewed. Before that, exact: 60 (FINDINGS 87) |
| 23 | 51¶ | **60** | open | this project, 2026-12-08: found numerically (FINDINGS 136); existence of a method with real algebraic coefficients proved by ChatGPT with interval arithmetic, checked (FINDINGS 147), not peer reviewed. Before that, exact: 68 (FINDINGS 89) |
| 24 | 54¶ | **65** | open | this project, 2026-12-08: found numerically (FINDINGS 131); existence of a method with real algebraic coefficients proved by ChatGPT with interval arithmetic, checked (FINDINGS 154), not peer reviewed. Before that, exact: 73 (FINDINGS 123) |
| 25 | 58¶ | **71** | open | this project, 2026-12-08: found numerically (FINDINGS 133); existence of a method with real algebraic coefficients proved by ChatGPT with interval arithmetic, checked (FINDINGS 155), not peer reviewed. Before that, exact: 76 (FINDINGS 123) |
| 26 | 60¶ | **76** | open | this project, 2026-12-08: found numerically (FINDINGS 134); existence of a method with real algebraic coefficients proved by ChatGPT with interval arithmetic, checked (FINDINGS 158), not peer reviewed. Before that, exact: 81 (FINDINGS 123) |
| 27 | 63¶ | **83** | open | this project, 2026-12-08: found numerically (FINDINGS 134); existence of a method with real algebraic coefficients proved by ChatGPT with interval arithmetic, checked (FINDINGS 159), not peer reviewed. Before that, exact: 88 (FINDINGS 92) |
| 28, 29, 30 | 66, 70, 72¶ | **88, 94, 100** | open | this project, 2026-12-08: found numerically (FINDINGS 156, 140, 152); existence of methods with real algebraic coefficients near these tableaux proved by interval arithmetic, checked twice (order 28: FINDINGS 224, by ChatGPT; orders 29, 30: FINDINGS 191, 190). With exact real algebraic coefficients: 94, 100, 106, constructed by ChatGPT for this project (FINDINGS 123); at order 28 since 2026-12-11: 89, existence proved by interval arithmetic and checked twice (FINDINGS 174); at orders 29 and 30 since 2026-12-11: 94 and 100, by the same method (FINDINGS 191, 190) |
| 31 | 75¶ | **107** | open | this project, 2026-12-08: found numerically, 110 digits (FINDINGS 162); existence of an exact method near it proved by ChatGPT with interval arithmetic, checked twice (FINDINGS 224). Before that: 113, numerical, constructed by ChatGPT for this project (FINDINGS 113). With exact real algebraic coefficients: 116, also by ChatGPT (FINDINGS 112). Not peer reviewed |
| 32 | 78¶ | **115** | open | this project, 2026-12-11: found numerically, 110 digits (FINDINGS 193); existence of exact methods near both stored tableaux proved by ChatGPT with interval arithmetic, checked twice (FINDINGS 224); earlier 118 (FINDINGS 170, the first explicit method of order 32 known to us). Not peer reviewed |
| 33 | 82¶ | **122** | open | this project, 2026-12-11: found numerically (FINDINGS 203); existence of methods with real algebraic coefficients near the three stored tableaux proved by ChatGPT with interval arithmetic, checked (FINDINGS 219), not peer reviewed. Before that, exact: 127 (FINDINGS 218). Before that: 186, the rational construction of FINDINGS 55; 155 and 130 (the latter modulo a prime only) from the constructions of `realization/nonlinear/build/`. Not peer reviewed |
| 34 | 85¶ | **131** | open | this project, 2026-12-12: found numerically (`realization/explicit34/`); existence of methods with real algebraic coefficients near the two stored tableaux proved by ChatGPT with interval arithmetic, checked (FINDINGS 219), not peer reviewed. Before that, exact: 143 (FINDINGS 218), 167 from the construction of FINDINGS 55 |
| 35 | 89¶ | **140** | open | ChatGPT for this project, 2026-12-12: real algebraic coefficients, existence proved with interval arithmetic, checked (FINDINGS 221), not peer reviewed. Before that: 158 (FINDINGS 218), 183 |
| 36 | 92¶ | **147** | open | ChatGPT for this project, 2026-12-12: real algebraic coefficients, existence proved with interval arithmetic, checked twice (FINDINGS 227), not peer reviewed. Before that: 148 (FINDINGS 221), 174 (FINDINGS 218), 189 |
| 37 | 96¶ | **157** | open | ChatGPT for this project, 2026-12-12 (as order 35; FINDINGS 221). Before that: 191 (FINDINGS 218), 196 |
| 38 | 99¶ | **166** | open | ChatGPT for this project, 2026-12-12 (as order 35; FINDINGS 221; also a 209-stage method). Before that: 202 from the construction of FINDINGS 55 |
| 39 | 103¶ | **172** | open | ChatGPT for this project, 2026-12-12: real algebraic coefficients, existence proved with interval arithmetic, checked twice (FINDINGS 225), not peer reviewed. The first method of this order known to us |
| 40 | 106¶ | **180** | open | ChatGPT for this project, 2026-12-12 (as order 39; FINDINGS 225). The first method of this order known to us |
| 41 | 110¶ | **187** | open | ChatGPT for this project, 2026-12-12: real algebraic coefficients, existence proved with interval arithmetic, checked twice (FINDINGS 228), not peer reviewed. The first method of this order known to us |
| 42–43 | 113–117¶ | **255, 262** | open | the construction of FINDINGS 55 with the refinement checked in FINDINGS 268 (`realization/nonlinear/PROOF.md`; the count of a proof: rational methods exist, none is stored). Before that: 266 (FINDINGS 263) |
| 44–49 | 120–140¶ | **266** | open | ChatGPT for this project, 2026-12-14 (as order 50; FINDINGS 263). Before that: 284 to 340, the construction of FINDINGS 55 |
| 50 | 143¶ | **266** | open | ChatGPT for this project, 2026-12-14: rational coefficients, built with the lemmas of `realization/nonlinear/build/NOTES.md`, checked twice (FINDINGS 263), not peer reviewed. Before that: 348, the construction of FINDINGS 55 |
| 51 | 147¶ | **347** | open | the construction of FINDINGS 55 with the refinement checked in FINDINGS 268 (`realization/nonlinear/PROOF.md`; the count of a proof: rational methods exist, none is stored). Before that: 348 (FINDINGS 264) |
| 52–59 | 150–175¶ | **348** | open | ChatGPT for this project, 2026-12-14 (as order 60; FINDINGS 264). Before that: 370 to 433, the construction of FINDINGS 55 |
| 60 | 178¶ | **348** | open | ChatGPT for this project, 2026-12-14: rational coefficients, built with the lemmas of `realization/nonlinear/build/NOTES.md`, checked twice (FINDINGS 264), not peer reviewed. Before that: 449, the construction of FINDINGS 55 |
| 61–91 | 182–311¶ | **446 to 767** | open | the construction of FINDINGS 55 with the refinement checked in FINDINGS 268 (`realization/nonlinear/PROOF.md`; the count of a proof: rational methods exist, none is stored). Before that: 466 to 761 at orders 61 to 87 (the construction as first written), 769 at orders 88 to 91 (FINDINGS 267) |
| 92–99 | 315–347¶ | **769** | open | ChatGPT for this project, 2026-12-15 (as order 100; FINDINGS 267). Before that: 813 to 921, the construction of FINDINGS 55 |
| 100 | 351¶ | **769** | open | ChatGPT for this project, 2026-12-15: rational coefficients, built with the lemmas of `realization/nonlinear/build/NOTES.md`, checked twice (FINDINGS 267), not peer reviewed; stored as a recipe and in factored form, `search/solutions/s769_p100_README.md`. Before that: 932, the construction of FINDINGS 55 |
| general $p$ | $6q-18$ for $p=2q\ge18$, $6q-14$ ($q$ even) or $6q-15$ ($q$ odd) for $p=2q+1\ge19$; about $0.236\,p^{3/2}$ for large $p$¶ | $\lfloor\frac23p^{3/2}+3p\rfloor$ ($p\ge3$) | | upper: this project, with ideas of Moenius (FINDINGS 55); linear term 3p from ChatGPT, checked twice (FINDINGS 268); proved in Lean 4, library `RKGen` (FINDINGS 273). Earlier: $p(p-1)/2+1$, extrapolation of explicit Euler. He and Huang state $(p^2-2p+8)/4$ for even $p$ (arXiv:2605.16995v2, not in v3; not checked here) |

## Notes

- **¶ Lower bounds from the caterpillar conditions (this project, 2026-12-07; proofs by hand, not peer reviewed).** The
  values at orders 5 to 15 in the next table, and $5q-11$, $5q-8$ in general, are formalized in Lean 4 (library
  `RKShort`, FINDINGS 269), and Lean also proves that 6, 7, 9, 11, 13, 15 and 17 stages are exactly the minima at orders 5
  to 11 (FINDINGS 270, 271, 277; order 11 through D. K. Zhang's Lean proof of the 17-stage method). The bound of about $0.236\,p^{3/2}$, $(2/3)(q-3)^{3/2}-q/2$ for $q=\lfloor p/2\rfloor\ge3$ (FINDINGS 50), is also proved
  in Lean, so Lean proves that the number of stages grows faster than linearly (FINDINGS 278). The other larger bounds
  described below (25 at order 14, and the bounds from order 16 on) are not formalized. The *caterpillar* (or *spine*) conditions are the conditions $b^T w\mathbf 1$ = exact value, for
  all products $w$ of at most $p-1$ factors $A$ and $C=\mathrm{diag}(c)$. They are the order conditions for linear systems
  $y'=M(t)y$. Over every field of characteristic 0 they already require

  | order $p$ | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 |
  |---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
  | stages | 6 | 7 | 9 | 11 | 13 | 15 | 17 | 19 | 22 | $\ge 24$ | $\ge 27$ | $\ge 30$ | $\ge 33$ | $\ge 36$ | $\ge 39$ | $\ge 42$ |

  In general $5q-11$ for $p=2q\ge12$ and $5q-8$ for $p=2q+1\ge11$ (FINDINGS 49, `realization/growth/PROOF.md`).
  At order 16 this gives 29; a separate proof excludes 29 stages (2026-12-08, FINDINGS 151, `realization/one_more/order16_29b/NOTES.md`, three separate checks).
  From order 18 on the bounds are larger: 35 at order 18, $5q-9$ for $p=2q\ge20$ and $5q-6$ for $p=2q+1\ge19$ (2026-12-08, FINDINGS 153, `realization/growth9b/NOTES.md`, two separate checks of the whole proof).
  From order 22 on they are larger again: $6q-19$ for $p=2q\ge18$ and $6q-16$ for $p=2q+1\ge19$, one more if $q$ is odd (2026-12-08, FINDINGS 160, `realization/growth10/NOTES.md`, two separate checks, which also closed two gaps). From order 32 on a further theorem gives more (2026-12-08, FINDINGS 161, `realization/growth11/NOTES.md`, two separate checks).
  At orders 20, 21, 22, 24, 25, 26, 28, 29 and 30 the bounds are one or two larger than that (2026-12-09, FINDINGS 163, `realization/growth12/NOTES.md`, two separate checks). At orders 17 and 18 separate proofs exclude 32 and 35 stages (2026-12-09, FINDINGS 166 and 164, `realization/one_more/order17_32/NOTES.md`, `realization/one_more/order18_35/NOTES.md`, two separate checks each). In formulas: $6q-18$ for $p=2q\ge18$; $6q-14$ for even $q$ and $6q-15$ for odd $q$, $p=2q+1\ge19$.
  The number of stages grows faster than linearly: at least $\frac23(q-3)^{3/2}-\frac q2$ with $q=\lfloor p/2\rfloor$
  (FINDINGS 50, `realization/superlinear/PROOF.md`). This formula is larger than the linear bounds at $p=148$ and from $p=150$ on; the count behind it, combined with that of FINDINGS 49, improves them from $p=62$ on. A longer argument improves them from $p=32$ on (FINDINGS 51,
  `realization/superlinear/step_two/NOTES.md`); together with FINDINGS 153, 160, 161 and 173 it gives 106 at order 40 and 349 at order 100 (all orders up to 100: `figures/lower_bounds.txt`). Theorem 11 of `realization/h1_lemmaIprime/` (FINDINGS 205) raises 37 orders from 46 on, to 351 at order 100.
  *The rate is optimal for linear problems:* explicit methods with about $\frac23p^{3/2}$ stages satisfy all caterpillar conditions of order $p$
  (FINDINGS 52, 53, `realization/quadratic/`; the joining construction with the refinement of FINDINGS 268 is proved in Lean 4, FINDINGS 274), for example 24, 61 and 184 stages at orders 12, 20 and 40. They do not have this order for nonlinear problems, so the upper bounds in the table above are not affected.
  *For linear problems, order 12 needs exactly 19 stages and order 13 exactly 22*, and order 14 exactly 25 (FINDINGS 60, 63, 265; existence proved with interval arithmetic).
  *Nonlinear problems have the same rate:* M. Moenius (doi:10.5281/zenodo.24887326, 2026-12-06; checked here, not peer reviewed) proves the lower bound with the same leading
  constant, one day before ours, and constructs methods of order $p$ with $\frac43p^{3/2}+O(p^{5/4})$ stages (FINDINGS 54).
  With our methods for linear problems this improves to at most $\lfloor\frac23p^{3/2}+3p\rfloor$ stages for every $p\ge3$ (FINDINGS 55, 268, `realization/nonlinear/PROOF.md`; proved in Lean 4, FINDINGS 273).
  Exact rational methods of orders 12, 13, 14 with 22, 26, 29 stages were in `realization/nonlinear/build/methods/` (removed 2026-12-12 as non-record methods; the build commands are in `realization/nonlinear/build/NOTES.md`; see realization/cleanup/METHODS.md) (FINDINGS 56; all order conditions checked here). Zhang states
  20, 23, 26 at these orders and 31, 34, 38, 42, 46, 51 at orders 15 to 20 (note §, read again 2026-12-08, not checked here).
  *Order 15:* a method with 28 stages and algebraic coefficients exists (proved and checked here, FINDINGS 82). *Numerical methods of this project* (80 digits, all order conditions tested, existence of exact methods not proved) have 37, 41, 45, 49 stages at orders 17, 18, 19, 20 (FINDINGS 66).

  The values for $p\le 13$ are attained, so up to order 13 explicit methods with $c=A\mathbf 1$ need the same number of
  stages for $y'=M(t)y$ as for nonlinear problems. (Order 12: FINDINGS 63, 67; order 13: FINDINGS 60, 71.) This continues at order 14: both linear and nonlinear problems need exactly 25 stages (FINDINGS 74, 265; the lower bound 25 is not a caterpillar bound). The results up to
  order 11, and $\lceil 3p/2\rceil$ for $p\ge 12$, are in `writeup/proof/short_proofs.tex` (order 10 there over $\mathbb R$ only); earlier,
  weaker improvements from order 12 on are in `realization/order12/README.md` and `realization/order13/PROOF.md` (FINDINGS 46-48). The separate proofs, each checked independently,
  are in `realization/order8/`, `order9/`, `order10_short/` and `order11/`; the checks are in `realization/checks/`
  (FINDINGS 37-43).
  *Priority:* for nonlinear methods D. K. Zhang's repository (next note) already stated 13 and 15 at orders 9 and 10
  over the reals, $\lceil 3p/2\rceil$ for $p\ge 11$, and 19, 26, 29, 32 at orders 12, 16, 18, 20 over the reals, using the conditions for all
  rooted trees. At orders 13 to 20 the bounds here are larger than those stated there (20, 21, 23, 26, 27, 29, 30, 32).

- **§ External claims: D. K. Zhang's repository `dzhang314/RKResearch` (FINDINGS 31, 33; AI-generated, not peer reviewed).**
  Checked here: the order-11 package (at least 17 stages, and a 17-stage tableau) and $s_{\min}(9)\ge 13$ build in Lean with
  the standard axioms only. Not checked here: explicit methods of orders 12, 13 and 14 with 20, 23 and 26 stages
  (revision 142293ce, read 2026-12-07), and of orders 15 to 20 with 31, 34, 38, 42, 46 and 51 stages. Methods with fewer stages were found in this project at all these orders (table above). The lower bound 19 at order 12 is
  stated there for the reals; the proof here (¶) is separate and holds in characteristic 0.

- **‡ Earlier proof of p+4 (this project, 2026-12-04; computer-assisted, not peer reviewed; superseded for $p\ge10$ by ¶).** No explicit RK method
  of order 9 has 12 stages, so $s_{\min}(9)=13$ (13-stage order-9 methods exist: Khashin 2009, Moenius 2026,
  and this project's). More generally $\mathrm{Sp}_n(9,12)=\emptyset$ for $0\le n\le 11$, hence $s\ge p+4$ for
  $9\le p\le 20$ (peeling, Lemma 1), and for every $p\ge9$ via a symbolic-$n$ elimination (FINDINGS 29). Proof:
  (B) = F(n,9,12) for all integer $n\ge0$ (FINDINGS 28) and (A) = F(m,8,11) for all integer $m\ge0$ (FINDINGS 29;
  last step an exact Gröbner elimination, per $m$ for $m\le12$ and with $m$ symbolic in general, the symbolic step
  implemented twice independently),
  with Butcher 1985 ($\mathrm{Sp}_n(8,10)=\emptyset$) and Butcher 1965. Only spine order conditions are used.
  Each piece was checked independently by a separate agent (`analysis/proof/CHECK_*.md`).

- **Orders up to 8.** The values $1,2,3,4,6,7,9,11$ are the terms of OEIS A187102.
  Stepanov (ETNA, 2025) and Zhang (2019 thesis, Thm. 1.27) state them too.
- **Lower bounds (†).** Zhang, Thm. 1.27, citing Butcher 1964 [J. Austral. Math. Soc.
  4, 179–194], 1965 [Math. Comp. 19, 408–417] and 1985 [BIT 25, 521–540] jointly, gives:
  $s\ge p+1$ for $p\ge5$; $s\ge p+2$ for $p\ge7$; $s\ge p+3$ for $p\ge8$.
  The 1985 bound is confirmed by the BIT abstract and by Stepanov. The split between the
  1964 and 1965 papers was not checked, because the AMS site refused access (HTTP 403).
  In the published literature no stronger lower bound for any $p\ge9$ was found. Zhang (2019) says "nothing is currently
  known" beyond these for $p\ge9$.
- **General upper bound.** Zhang, Prop. 1.28: Richardson extrapolation of $p$ runs of
  explicit Euler with step sizes $h, h/2, \dots, h/p$ is an explicit RK method of order $p$
  with $s = 1 + \sum_{j=1}^{p}(j-1) = p(p-1)/2+1$ stages, since the first stage is shared.
  This gives 46 stages for $p=10$. It is far weaker than the specific constructions for every
  $p\le 14$.
- **Monotonicity.** $s_{\min}(p)\le s_{\min}(p+1)$, because a method of order $p+1$ also has
  order $p$. So the upper bound for $p$ is the smallest stage count known for any order
  $\ge p$. This gives the order-13 entry (35), and gave 25 at order 11 before 2026-12. An earlier version of this table
  wrongly listed the extrapolation bounds 56 and 79 for them.
- **Order 9, 13 stages.** Khashin (Canad. Appl. Math. Quart. 17(3), 2009) found the
  method numerically. Moenius (Zenodo preprint, Nov 2026) claims exact algebraic
  coefficients, with all 486 order conditions verified in exact arithmetic. This is a
  different method from Khashin's.
  **Checked here (2026-12-02):** `verify_moenius13.py` was written without reading or running
  the preprint's scripts. It works in $R = \mathbb{Q}[t,y]/(F(t),\,y^2-P_1(t)y-P_0(t))$, with
  $t=c_3$, $y=c_{12}$, $\deg F = 8$, using the deposited data (copy in
  `data/moenius13_order9_tower.json`, SHA-256 matches the paper). Results:
  - All 486 conditions $b^T\Phi(t)=1/\gamma(t)$, $|t|\le 9$, reduce to 0 in $R$, with $c = A\mathbf 1$.
  - The bushy order-10 condition fails.
  - A perturbed tableau fails, which shows the checker can detect a violated condition.
  - $F$ has 8 sign changes in $[0,1]$, isolated with rational endpoints, so all its roots are
    real. $D=P_1^2+4P_0>0$ on every isolating interval, by exact interval arithmetic. That gives
    16 real points $(t_0,y_0)$, and evaluation at any of them is a ring homomorphism to
    $\mathbb{R}$, so each is a real 13-stage method of order 9.
  The claims that $K$ is a field of degree 16 and totally real were not checked; the bound
  does not depend on them. So $s_{\min}(9)\le 13$ holds rigorously, provided this checker
  is correct.
- **Order 10, 15 stages.** Stepanov, published in ETNA 63 (2025) 609–626 (received Sept 2025,
  accepted Nov 2025). The paper derives a 7-parameter family analytically, with
  coefficients in a quadratic extension of $\mathbb{Q}(\alpha,\beta)$, where $\alpha,\beta$
  are the interior 6-point Lobatto nodes. Order 10 follows from the construction, through
  simplifying assumptions and reductions of the order conditions. The paper does not report
  an independent check of all 1205 conditions. Exact values for the recommended member are at
  doi:10.5281/zenodo.15429897.
  **Checked here (2026-12-02):** `verify_stepanov15.py` evaluates all 1205 conditions
  $b^T\Phi(t) = 1/\gamma(t)$, $|t|\le 10$, in exact arithmetic in $\mathbb{Q}(\alpha,\sqrt3)$
  for the Zenodo coefficients (copy in `data/stepanov15_order10.txt`). All 1205 hold exactly,
  and $c_i=\sum_j a_{ij}$ holds. All 1842 conditions of order 11 fail, so the order is exactly 10. The abstract contrasts this "analytically derived" result with
  Zhang's 16-stage method, which was "found by numerical search".
- **Order 10, 16 stages.** Zhang (Numer. Algorithms 96, 2024) found this method by
  numerical search, without simplifying assumptions. There is no formal proof of order.

## Diagonally implicit methods (DIRK: $A$ lower triangular, any diagonal)

| order $p$ | 12 | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 | 21 | 22 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| lower bound | 15 | 18 | 20 | 23 | 25 | 28 | 30 | 33 | 35 | 38 | 40 |
| methods stated by Zhang | 15 | 18 | 21 | 24 | 27 | 30 | 34 | 38 | 42 | | |
| this project (FINDINGS 70, 75, 81, 93, 94, 104, 125, 135, 139) | | | **20** | **23** | **26** | **29** | 32 (numerical) | 36 (numerical) | 39 (numerical) | 43 (numerical) | 47 (numerical) |

The methods with 20 and 23 stages at orders 14 and 15 have real algebraic coefficients, and their existence is proved and checked here (not peer reviewed), so these numbers are the minimum over the reals. The method with 26 stages at order 16 is proved to exist in the same way, so the minimum there is 25 or 26; the same holds for 29 stages at order 17, where the minimum is 28 or 29.

In general at least $5q-15$ stages for $p=2q\ge12$ and $5q-12$ for $p=2q+1\ge13$ (this project, 2026-12-08, FINDINGS 58, checked independently, not peer reviewed; only the
caterpillar conditions are used). From order 26 on the bounds are better: 51, 55, 57, 60, 63, 66, 69, 72 at orders 26 to 33, 93 at order 40, 125 at order 50, 321 at order 100 (FINDINGS 157, 165, all values in `realization/dirk/lower3/dirk_bounds.txt`). The values 15 and 18 are also Zhang's. Zhang's methods were not checked here, except for tests of those of orders 12 and 13 (FINDINGS 58). If no diagonal entry is zero, as for SDIRK methods, at least
$p(p+2)/8$ stages are needed (Zhang), and SDIRK methods with at most $p^2/8+15p/8$ stages exist for $p\ge3$ (FINDINGS 57).

## References

- J. C. Butcher, On Runge–Kutta processes of high order, J. Austral. Math. Soc. 4 (1964) 179–194.
- J. C. Butcher, On the attainable order of Runge–Kutta methods, Math. Comp. 19 (1965) 408–417.
- J. C. Butcher, The non-existence of ten stage eighth order explicit Runge–Kutta methods, BIT 25 (1985) 521–540. doi:10.1007/BF01935372
- A. R. Curtis, An eighth order Runge–Kutta process with eleven function evaluations per step, Numer. Math. 16 (1970) 268–277.
- A. R. Curtis, High-order explicit Runge–Kutta formulae, their uses, and limitations, J. Inst. Math. Appl. 16 (1975) 35–52.
- E. Hairer, J. Inst. Math. Appl. 21 (1978) 47–59 (title not checked).
- T. Feagin, A tenth-order Runge–Kutta method with error estimate, Proc. IAENG Conf. Sci. Comput. (2007).
- T. Feagin, High-order explicit Runge–Kutta methods using m-symmetry, Neural Parallel Sci. Comput. 20 (2012) 437–458.
- S. I. Khashin, A symbolic-numeric approach to the solution of the Butcher equations, Canad. Appl. Math. Quart. 17(3) (2009).
- D. K. Zhang, Discovering new Runge–Kutta methods using unstructured numerical search, undergraduate thesis, Vanderbilt (2019), arXiv:1911.00318; published as: An explicit 16-stage Runge–Kutta method of order 10 discovered by numerical search, Numer. Algorithms 96 (2024) 1243–1267. doi:10.1007/s11075-024-01783-2
- M. Stepanov, On Runge–Kutta methods of order 10, ETNA 63 (2025) 609–626. doi:10.1553/etna_vol63s609, arXiv:2504.17329
- M. Moenius, An explicit 13-stage Runge–Kutta method of order 9 with exact algebraic coefficients, Zenodo preprint (2026). doi:10.5281/zenodo.23874041
- OEIS A187102, https://oeis.org/A187102
