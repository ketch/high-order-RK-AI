# Literature on parallel explicit RK methods: what the papers say about P(p)

**Current status (2026-12-12):** questions (a) and (b) of "Consequences for our work", item 2, are answered: P(7) = 2 exactly (FINDINGS 204) and P(8) = 2 numerically (FINDINGS 169, `NOTES.md`). Later results: `README.md`.

Checked on 2026-12-09: ../checks/literature_a/CHECK.md; corrections applied.

Written 2026-12-09 by a research agent, from the PDFs in `literature/` (not committed). Checked by a second agent (see above).

**Labels.** [Q] stated in the paper, at the location given (page numbers are the journal's printed page numbers).
[H] my interpretation, summary or a consequence I drew. [N] my own numerical or exact-arithmetic check (scripts were
in a scratch folder outside the repository and are not kept; each check is described well enough to redo).

**Notation.** p is the classical order. P(p) (defined in `README.md`) is the least number of processors with which
some explicit RK method of order p can be evaluated in p sequential steps. S(p) is the least number of stages for
order p. A stage's *level* is the length of the longest dependency chain ending at it (stage 1 has level 0); *depth*
is 1 + the largest level. The papers use other words for the same things; the table maps them.

| our term | Norsett-Simonsen 1989, Iserles-Norsett 1990 | Jackson-Norsett 1995 | Kiehl 1995 |
|---|---|---|---|
| depth (number of sequential steps) | mu in a {nu, mu, sigma}-implementation ("p-stages" = parallel stages) | the "p" of a "p-parallel q-processor" formula | s_p, "parallel stages" |
| processors | nu | q | r (only in Remark 3.5 and Section 6) |
| order | p | nu (Greek; their p is the depth) | p |

## Answer to the main question

**[H] None of the four papers contains, or rules out, an explicit method of classical order 6 with 7 stages, depth 6
and two processors.** None of them treats order 6 specifically for explicit methods (their general constructions,
Euler extrapolation in Jackson-Norsett Theorem 3.2 and Kiehl Lemma 3.1, reach depth 6 with more stages and processors) (I searched all four texts for
"sixth", "6th", "order 6", "seven", "7-stage"; the only hits are an implicit 3-stage order-6 method in a
numerical experiment of Norsett-Simonsen, p. 116). The only explicit methods with depth p and few processors
that they exhibit are order-5 six-stage methods on two processors (below). So our 7-stage example
(`../checks/connections_b/classical_p6_s7_depth6_1_1_1_2_1.txt`) is not known from these papers.

**However, P(6) = 2 itself is not new and does not need our numerical example.** Extrapolation of the explicit
midpoint rule (Gragg's method, no smoothing step) with step numbers 2, 4, 6 is an explicit RK method with 10 stages,
classical order 6 and depth 6 that runs on 2 processors in 6 steps, with rational coefficients. Jackson-Norsett
(p. 58) remark that pairing the k-step and (p-k)-step Euler sequences on one processor halves their processor count
(one processor per Euler sequence, so p processors), and that the midpoint rule as base method halves it again after
this pairing, to about p/4 [Q], and Ketcheson and bin Waheed (2014), Table 1, give for extrapolated midpoint (order p even) s = (p^2+4)/4 stages,
p sequential stages, and ceil((p+2)/4) processes [Q, arXiv:1305.6165v3, Table 1, opened today]. I checked this
exactly [N]: written as one RK tableau, midpoint extrapolation with step numbers 2, 4, ..., p satisfies all order
conditions through order p and fails all at order p+1, for p = 4, 6, 8 (exact rational arithmetic, all 115 trees of
order 8 for p = 8); its depth is p; and a list schedule fits it into p steps on floor(p/4)+1 processors for
p = 4, 6, ..., 16 (which equals ceil((p+2)/4) and also the counting bound ceil((s-1)/(p-1)) for this tableau).
**The check (`../checks/literature_a/CHECK.md`, Section 3) closes both gaps for every even p.** Order: the
h^2-expansion of Gragg's method for an even number of steps (Hairer-Norsett-Wanner I, Section II.9, formula (9.18),
p. 229) gives order >= p after extrapolation, and depth p gives order <= p (Iserles-Norsett Theorem 1). Schedule: the
p/2 chains (2k-1 stages each, independent after stage 1) are packed by McNaughton's wrap-around rule into p-1 time
units; a split chain runs its first part at the start of the next processor and its rest at the end of the current
one, which respects precedence. This uses ceil(r^2/(2r-1)) = floor(p/4)+1 processors (r = p/2), equal to the counting
bound, for every even p; `../checks/literature_a/check_midpoint_extrap.py` builds and verifies the schedule for all
even p <= 40. So:

- **P(p) <= ceil((p+2)/4) = floor(p/4) + 1 for every even p** [Q for the count, Ketcheson-bin Waheed Table 1; proof
  of order and schedule in CHECK.md Section 3]. This is
  better than the bound P(p) <= ceil(p/2) used in `../connections/NOTES.md`, Section 5.1, and in `README.md`. For odd
  p I found nothing better than ceil(p/2) in these papers (Euler extrapolation: ceil(p/2) processors, Ketcheson-bin
  Waheed Table 1 [Q]; PIRK with Gauss correctors, van der Houwen-Sommeijer 1990, as cited in NOTES).
- P(6) = 2 exactly (lower bound (S(6)-1)/(p-1) = 6/5 > 1; upper bound from the 10-stage midpoint extrapolation). What
  our 7-stage example adds is that the least number of stages, S(6) = 7, is reachable at depth 6 on 2 processors.
  [H]

## 1. S. P. Norsett, H. H. Simonsen, "Aspects of parallel Runge-Kutta methods"

In: A. Bellen, C. W. Gear, E. Russo (eds.), *Numerical Methods for Ordinary Differential Equations* (L'Aquila 1987),
Lecture Notes in Mathematics 1386, Springer, 1989, pp. 103-117, doi:10.1007/BFb0089234. Scanned; the OCR text is
usable, and I read the tableau from the page image.

- [Q, Section 3, pp. 106-107] Definitions: digraph of A (edge (i,j) when a_ij != 0); s-loops; a method is
  sigma-implicit if its longest loop has length sigma (explicit = 0-implicit). A *processor partitioning* splits the
  stages into nu sets P_1..P_nu; a *level partitioning* splits each P_l into L_{l,1}..L_{l,mu}. Condition (b) on
  p. 107 as printed allows a_ij != 0 for i in L_{t,s}, j in L_{q,r} with q != t and r <= s (non-strict), i.e. as
  printed a stage may use a stage of another processor on the same level. Iserles-Norsett (p. 468) print r < s for
  that case. [H: the non-strict inequality looks like a misprint; with it, "level" would not mean a parallel step.]
- [Q, Theorem 2, p. 109] The order of an explicit RK method with a {nu, mu, sigma}-implementation cannot exceed mu,
  whatever the number of processors; proof deferred to Iserles-Norsett.
- [Q, p. 109] They state the sequential facts: order equal to the number of stages is possible when the number of
  stages is "less than 4" (sic; the correct fact is up to 4 stages), and for more than 4 stages the order is smaller
  than the number of stages; and the hope of getting order p with p parallel stages.
- [Q, pp. 109-110] A six-stage order-5 scheme attributed to Butcher with a level partitioning on 2 processors and 5 levels
  ("a {2, 5, 0}-implementation", order 5 with 5 parallel stages), then the question (p. 110, italic): whether
  explicit RK methods of order p with p parallel stages can always be found.
- [N] **The printed tableau has a misprint.** As printed (c = 0, 1/8, 1/4, 1/2, 3/4, 1; b = (7, 0, 32, 12, 32, 7)/90;
  row 5 = 21/16, -15/8, 3/4, 9/16) it fails one of the two order-3 conditions (b A c = 0.15, not 1/6). Keeping every
  other printed entry, the order-5 conditions have the unique solution a51 = 15/16, a52 = -3/2 (row 6 as printed);
  with that change the method has order exactly 5 (all 17 conditions through order 5 hold in exact arithmetic, 14 of
  the 20 order-6 conditions fail). Iserles-Norsett (p. 470) print the same entries 21/16, -15/8.
- [N] Dependencies of the corrected method: stage 3 uses stages 1-2 (a31 = 0, a32 = 1/4), stage 4 uses stages 1-2
  (a43 = 0), so the levels are 0, 1, 2, 2, 3, 4: depth 5 on 2 processors, with stages 3 and 4 in parallel. The level
  partitioning printed on p. 110 puts stage 3 on the same level as stage 2 (L_{2,2} = {3}), which is inconsistent with
  a32 != 0 under the strict rule; Iserles-Norsett (p. 470) give the consistent partition (stages 3 and 4 on level 3).
- [Q, Section 4, p. 110] Strictly diagonal ("parallel DIRK") methods have maximal order 2 (credited to Jackson-Norsett).
- [H] No processor bound, no statement about order >= 6 for explicit methods.

## 2. A. Iserles, S. P. Norsett, "On the theory of parallel Runge-Kutta methods"

IMA J. Numer. Anal. 10 (1990) 463-488, doi:10.1093/imanum/10.4.463. OCR text with gaps; key pages read from images.

- [Q, Section 2, pp. 466-468] The digraph framework of paper 1, with condition (b) of the level partitioning using
  r <= s within one processor and r < s across processors (p. 468). They state that a {nu, mu, sigma}-implementation can be
  executed on nu MIMD processors in mu cycles (p. 468). For explicit and diagonally implicit methods
  each L_{l,j} has at most one vertex (p. 468-469).
- [Q, Theorem 1, p. 469] The order of an explicit RK method with a {nu, mu, 0}-implementation is at most mu,
  regardless of nu. Proof: by induction A^k c vanishes on the first k+1 levels, so b^T A^{mu-1} c = 0, and the
  condition for the tall tree with mu+1 nodes fails.
- [Q, pp. 469-470] For 1 <= m <= 4 there are m-stage methods of order m, so parallelism cannot help there; for more
  than four stages (the paper prints five, a slip) the order is below the number of stages and parallelism can help. Example: the six-stage fifth-order method attributed to "(Butcher, 1965)" with the {2, 5, 0} partition
  L_{1,3} = {3}, L_{2,3} = {4} (p. 470); same misprinted row 5 as in paper 1 (see the [N] item above). They note that
  Jackson and Norsett had already discussed its parallel implementation.
- [Q, p. 470] Their conclusion for explicit methods: two processors do better than one, but they judge that explicit
  methods gain little from parallelism across the method, and turn to implicit methods for the rest of the paper.
- [H] Reference list: "Butcher 1965" is *On the attainable order of Runge-Kutta methods*, Math. Comp. 19, 408-417. I
  searched the OCR text of the project copy of that paper (`literature/Butcher-1965-nonexistence.pdf`) for the
  tableau's entries and did not find it; the attribution is unconfirmed.
- [Q, Sections 3-5] Perturbed collocation, block-diagonal methods, and two-processor two-cycle fourth-order L-stable
  or A-stable DIRK methods (method (1.1), p. 465; optimality of order 4 for two-stage DIRK, Section 5). Not about
  explicit methods.
- [H] No lower bound on processors; no mention of order 6.

## 3. K. R. Jackson, S. P. Norsett, "The potential for parallelism in Runge-Kutta methods. Part 1: RK formulas in standard form"

SIAM J. Numer. Anal. 32 (1995) 49-82, doi:10.1137/0732002 (received 1991). Text layer is good.

- [Q, Section 2, p. 54] Definition: a formula is *s-stage p-parallel q-processor* if p is the least number of time
  units in which the s stages can be evaluated and q is the least number of processors with which that p is attained.
  Equivalently, p blocks ("super-stages") of at most q stages each. With their p = our depth and q = our processor
  count, **our P(p) is the least q over p-parallel formulas of order p.**
- [Q, Theorem 2.1, p. 55] If the minimal polynomial of A is prod (x - gamma_i)^{r_i}, the order is at most
  r + d + delta (r = sum r_i, d = number of distinct nonreal eigenvalues, delta = 1 if A has a nonzero real
  eigenvalue).
- [Q, Section 3, pp. 55-56] For explicit formulas the first block can contain only Y = y_n (all identical), block k
  depends only on blocks 1..k-1; for good load balance s is about p q.
- [Q, Theorem 3.1, p. 56] For a p-parallel explicit formula the stability polynomial has degree at most p, so the
  order is at most p (from A^p = 0), and if the order is nu <= p the coefficients of z^i, i > nu, are b^T A^{i-1} e.
- [Q, Theorem 3.2, p. 57] For every p there is a p-parallel family of embedded explicit formulas of orders 1..p
  (with interpolants and freely chosen higher stability coefficients). Proof: processor k runs k Euler steps,
  then polynomial extrapolation. They note van der Houwen and Sommeijer found this independently.
- [Q, p. 58] **The question.** They attribute to van der Houwen and Sommeijer the question of how many processors a
  p-parallel formula of order p needs (our P(p)). They remark that one processor can compute both the k-step and the
  (p-k)-step Euler approximations in p time units, which halves the processor count, and that using the explicit
  midpoint rule as base method halves it again (possibly losing the free choice of stability polynomial); they
  believe their construction grossly overestimates the stages and processors needed. [H] No formula for the count
  is given there; Ketcheson-bin Waheed's Table 1 gives ceil((p+2)/4) for midpoint extrapolation (see above).
- [Q, p. 58, Fig. 3] Every member of Kutta's 3-parameter family of order-5 six-stage formulas has a65 = 0, so it is
  5-parallel 2-processor; Fig. 3 shows a corrected formula from HNW I, Exercise 5, p. 154. Also Butcher's 2-parameter
  family of six-stage order-5 formulas (Butcher 1987 book, p. 199) with v = 0 has a43 = 0, again 5-parallel
  2-processor. [N] I checked the Fig. 3 tableau: order exactly 5 in exact arithmetic; levels 0,1,2,3,4,4.
- [Q, p. 58] They state that Theorem 3.2 gives the same saving (depth p) for all higher orders, without keeping the
  number of processors small.
- [Q, p. 59] Five stages are needed for an explicit pair of orders 3 and 4, but a 4-parallel 2-processor pair exists.
  Continuous explicit RK: Owren and Zennaro showed that orders 3, 4, 5 need 4, 6, 8 stages; least known for orders
  6, 7, 8: 11, 16, 22.
- [Q, Sections 4-6] Strictly diagonal implicit formulas have order at most 2 for nonlinear f (Theorem 4.3); DIRK
  order bounds in terms of parallelism and multiplicity of diagonal entries (Theorem 5.1, Corollary 5.2); fully
  implicit formulas (Section 6). Not about explicit methods.
- [H] No lower bound on q beyond the trivial one, and nothing about orders >= 6 with few processors.

## 4. M. Kiehl, "Parallel one-step methods with minimal parallel stages"

Appl. Numer. Math. 17 (1995) 397-409, doi:10.1016/0168-9274(95)00071-2.

- [Q, pp. 398-399] Quotes the sequential bounds s >= p (p <= 4), p+1 (p = 5, 6), p+2 (p = 7), p+3 (p >= 8) from HNW I.
  Defines a *parallel stage*: a group of evaluations with mutually independent arguments, using only information from
  earlier parallel stages; s_p = number of parallel stages. Assumes negligible communication cost (p. 398) and enough
  processors (p. 399; also Section 6, p. 408).
- [Q, Lemma 3.1, p. 400] For explicit RK methods of order p the least number of parallel stages is exactly p. Lower
  bound from the linear test problem y' = (shift matrix) y of size p+1 (p. 399): after l parallel stages the
  stages lie in span{e_2..e_{l+1}}. Upper bound: parallel Euler extrapolation, and midpoint extrapolation with
  h_i = h/(2i) when the smoothing step is omitted. Kiehl credits the result to Norsett-Simonsen or to Skeel and
  Tam (1992).
- [Q, Theorem 3.4, p. 401] The bound s_p >= p holds for any explicit one-step method (not only RK), under a
  uniformity assumption on the error constant over orthogonal transformations of f; Remark 3.8 (p. 403): the
  test problems are linear, so the bound holds for methods that have order p only on linear problems.
- [Q, Remark 3.5, p. 401] With r processors, s <= r s_p. [H] This is the counting bound behind our
  (S(p)-1)/(p-1) <= P(p); Kiehl does not turn it into a bound on processors.
- [Q, Lemma 4.1, p. 405; Theorem 5.2, p. 407] For ROW methods: order 2p needs at least p parallel stages; for
  singly diagonal ROW methods, s_p >= p - 1 for p <= 32 (a computer-algebra gcd check; Remark 5.4 conjectures it for
  all p).
- [Q, Section 6, p. 408] For parallel extrapolation the number of processors has to be more than p/2 (with
  references to Kappeller-Kiehl); results for fewer processors are in van der Houwen-Sommeijer 1991. [H] This concerns
  particular extrapolation codes, not a lower bound for all methods.
- [H] Kiehl bounds parallel stages, not processors. No statement about order 6.

## Comparison with our bounds

- [H] Nothing in these papers contradicts (S(p)-1)/(p-1) <= P(p). All four state only "depth >= p" (Theorem 2 of
  paper 1, stated there without proof and proved in paper 2; Theorem 1 of paper 2, Theorem 3.1 of paper 3, Lemma 3.1 and Theorem 3.4 of paper 4), always via the tall
  tree / stability polynomial / linear test problem. None gives any lower bound on the number of processors; P(p) >= 2
  for p >= 5 is implicit in the statement that s >= p+1 stages are needed for p >= 5, but no paper says it.
- [H] The upper bound P(p) <= ceil(p/2) in `README.md` and NOTES Section 5.1 is weaker than what is known for even
  p: midpoint extrapolation gives ceil((p+2)/4) (Ketcheson-bin Waheed 2014, Table 1; idea already in Jackson-Norsett
  p. 58). The open question "p^{1/2} or p" is unchanged, but the constant in the linear upper bound is about 1/4.
- [H] Known small values: P(1) = ... = P(4) = 1 (classical methods with s = p); P(5) = 2 (Butcher's or Kutta's
  six-stage methods, papers 1-3); P(6) = 2 (midpoint extrapolation, 10 stages; and our 7-stage method).
  P(7): lower bound 2 from (S(7)-1)/6 = 8/6; upper bound ceil(7/2) = 4 from Euler extrapolation; P(8) is 2 or 3
  (lower bound (S(8)-1)/7 = 10/7 with S(8) = 11; upper bound 3 from midpoint extrapolation).

## Consequences for our work

1. Correct `README.md` and NOTES Section 5.1: the upper bound for even p is ceil((p+2)/4) (Ketcheson-bin Waheed 2014,
   Table 1; order and schedule proved for every even p in CHECK.md Section 3), and P(6) = 2 follows from an exact
   rational method. Keep the 7-stage example as "least stages at least depth", not as evidence for P(6) = 2.
2. Natural next questions [H]: (a) is P(7) = 2 (a depth-7 method of order 7 on two processors; at most 13 stages
   with 2 processors and 7 steps, versus S(7) = 9)? (b) is P(8) = 2? (c) does the least number of stages at depth p
   exceed S(p) for some p (still open; nothing in these papers)?
3. If we cite the Butcher order-5 two-processor method, cite the corrected row 5 (a51 = 15/16, a52 = -3/2), or the
   Kutta-family method of Jackson-Norsett Fig. 3, which is correct as printed.
4. The question "how many processors for depth p" is attributed in Jackson-Norsett (p. 58) to van der Houwen and
   Sommeijer; the question "can depth p always be reached" is posed in Norsett-Simonsen (p. 110) and answered
   (yes, by extrapolation) in Jackson-Norsett Theorem 3.2 and Kiehl Lemma 3.1.

## Further papers worth getting

- R. D. Skeel, H.-W. Tam, *Limits of parallelism in explicit ODE methods*, Numer. Algorithms 2 (1992) 337-349,
  doi:10.1007/BF02139473 (Crossref). Credited by Kiehl with the bound s_p = p; may say more about processors.
- H.-W. Tam, R. D. Skeel, *Stability of parallel explicit ODE methods*, SIAM J. Numer. Anal. 30 (1993) 1179-1192,
  doi:10.1137/0730061 (Crossref).
- P. J. van der Houwen, B. P. Sommeijer, *Iterated Runge-Kutta methods on parallel computers*, SIAM J. Sci. Stat.
  Comput. 12 (1991) 1000-1028, doi:10.1137/0912054 (Crossref). Kiehl cites it for fewer than p/2 processors.
- K. Burrage, *Parallel and Sequential Methods for Ordinary Differential Equations*, Oxford University Press, 1995,
  doi:10.1093/oso/9780198534327.001.0001 (Crossref). Survey; content not seen.
- I. Lie, *Some aspects of parallel Runge-Kutta methods*, Tech. Report 3/87, Norwegian Institute of Technology,
  Trondheim, 1987 (cited by papers 1 and 3; no DOI; low priority).
- Already available: Hairer-Norsett-Wanner I, Section II.9, formula (9.18), p. 229 (h^2-expansion behind the order of
  the extrapolated midpoint method), to cite
  for the midpoint-extrapolation bound; Ketcheson-bin Waheed, Commun. Appl. Math. Comput. Sci. 9 (2014) 175-200,
  arXiv:1305.6165 (Table 1 read today in the arXiv v3 text).
