# Literature on stage counts of explicit Runge-Kutta-Nystrom methods: what Sommeijer (1993) says

Checked on 2026-12-09: ../checks/literature_a/CHECK.md; corrections applied.

Written 2026-12-09 by a research agent, from the PDF in `literature/` (not committed). Checked by a second agent (see above); no corrections were needed.

**Labels.** [Q] stated in the paper, at the location given (printed page numbers). [H] my interpretation, or an
argument of mine (given in full where it matters).

**Notation.** An explicit RKN method for y'' = f(t, y) has stages Y_i = y_n + c_i h y'_n + h^2 sum_j a_ij f(Y_j)
with A strictly lower triangular, and outputs y_{n+1} = y_n + h y'_n + h^2 b^T F, y'_{n+1} = y'_n + h d^T F
(Sommeijer's (2.1)). Depth and levels are defined from A as in `../parallel/LITERATURE.md`. S_RKN(p) is the least
number of stages for order p.

## 1. B. P. Sommeijer, "Explicit, high-order Runge-Kutta-Nystrom methods for parallel computers"

Appl. Numer. Math. 13 (1993) 221-240, doi:10.1016/0168-9274(93)90145-H (confirmed on Crossref). Text layer usable.

**Definitions.**
- [Q, p. 222] *Effective stages*: a method needs M effective stages if all its f-evaluations take M times the time of
  one evaluation (with concurrent evaluations on a parallel computer counted once).
- [Q, Definition 2.1, p. 223] The order is min(p1, p2), where y_{n+1} has local error O(h^{p1+1}) and y'_{n+1} has
  O(h^{p2+1}).

**Construction (PIRKN).**
- [Q, pp. 224-225, (2.4)-(2.5)] Take an s-stage implicit RKN corrector, apply m fixed-point iterations starting from
  the predictor Y^(0) = e y_n + c h y'_n. The result is an explicit RKN method with (m+1) s stages, evaluated in
  m+1 effective stages on s processors.
- [Q, Theorem 2.2, p. 225] If the corrector has order p and the predictor order q, the PIRKN method has order
  min(p, 2m + q): each iteration gains two orders. With q = 2, m = ceil((p-2)/2) iterations reach order p
  (Remark 2.3, p. 225).
- [Q, (2.6), pp. 225-226] Correctors from RK methods: an s-stage RK method (A_RK, b_RK, c_RK) of order p gives an
  s-stage RKN method of order p with A = A_RK^2, b = A_RK^T b_RK, d = b_RK (citing Hairer 1979). Gauss gives p = 2s,
  Radau IIA p = 2s - 1.
- [Q, Section 2.3, p. 226] With a Gauss corrector the PIRKN method has order 2s with only s effective stages (on s
  processors). Sommeijer calls this optimal and states, without proof or reference, that an s-stage explicit RKN
  method cannot have order above 2s, and that order 2s is reached only for s = 1.
- [Q, Table 3, p. 229] Selected methods (iterations m, processors = corrector stages s, order): (1, 2, 4),
  (2, 3, 5), (3, 4, 8), (4, 5, 9), (5, 6, 12); several other (m, s) choices have empty stability intervals (p. 229).
- [Q, Conclusions, pp. 238-239] Gauss-based PIRKN: order p with p/2 effective evaluations, called optimal within
  explicit RKN methods; Radau-based: (p+1)/2.

**Stage counts of sequential RKN methods mentioned** (all [Q]; these are existence results, i.e. upper bounds):
- p. 222: Hairer's order-10 method needs 11 evaluations per step, while all known RK methods of order 10 need at
  least 17. Sommeijer knows of no RKN method of order above 10 in the class with the least number of evaluations.
- p. 230: Nystrom's 1925 method of order 4 with 3 stages (N4); Hairer's order-8 method with 8 stages (H8, Hairer
  1977); Hairer's order-10 method with 11 stages (H10, Hairer 1982); Beentjes-Gerritsen order 8 with 9 stages
  (one extra stage for an embedded order-7 solution). He knows of no higher-order method with the fewest stages
  possible.
- p. 222 (embedded pairs): Dormand-Prince 7(6) with 9 stages; Fehlberg-Filippi-Graf 10(11) with 17; Filippi-Graf
  11(12) with 20, and p+1(p) pairs for p = 7..10 with 9 to 17 stages.

**Order-condition framework.** [H] Sommeijer does not use trees at all: the order of PIRKN methods is proved by the
fixed-point error recursion (Theorem 2.2), and the corrector's order is taken from the RK method via (2.6). Nystrom
trees: not found in this paper. (For the framework, Hairer-Norsett-Wanner I, Section II.14, in `literature/`, and
Hairer-Wanner 1975, below.)

**Lower bounds.** [H] Not found in this paper beyond the unproved "order <= 2s" statement of Section 2.3. No lower
bound on stages above p/2, and no statement about processors beyond the PIRKN constructions.

## 2. A short argument for the depth bound (mine)

[H] For explicit RKN methods, *order <= 2 x depth*, hence order <= 2 s. Apply the method to y'' = lambda y with
z = h^2 lambda. If the depth is k, then A^k = 0, so Y = sum_{j<k} (zA)^j (e y_n + c h y'_n). The coefficient of y_n
in y_{n+1} is a polynomial of degree <= k in z, while the exact one is sum_j z^j/(2j)!, so p1 <= 2k+1. The
coefficient of y_n in y'_{n+1} is (z/h) times a polynomial of degree <= k-1 in z, while the exact one is
(1/h) sum_{j>=0} z^{j+1}/(2j+1)!; the z^{k+1}/h term is missing, an error of order h^{2k+1}, so p2 <= 2k. Hence
order = min(p1, p2) <= 2k. This is the analog of Iserles-Norsett's Theorem 1 and Kiehl's Lemma 3.1 for RK methods.
With Section 2.3 of Sommeijer it gives: **the least depth of an explicit RKN method of even order p is p/2, reached
with p/2 processors (Gauss-based PIRKN).** For odd p the bound gives depth >= (p+1)/2, reached by Radau-based PIRKN
with (p+1)/2 processors.

## Answers to question C

- Known minimal stage counts for explicit RKN methods: not found in this paper. It reports only existence: order 4
  with 3 stages, order 8 with 8, order 10 with 11 (p. 230; p. 222). Together with Hairer-Norsett-Wanner I, Section
  II.14 (order 5 with 4 stages, as already quoted in `../connections/NOTES.md`, Section 5.3), these are upper bounds:
  S_RKN(4) <= 3, S_RKN(5) <= 4, S_RKN(8) <= 8, S_RKN(10) <= 11. [H]
- Lower bounds: only the trivial order <= 2s (stated without proof on p. 226; proved above). [H]
- Parallel: depth p/2 suffices for even p with p/2 processors (PIRKN), and is necessary (argument above). The analog
  of P(p) for RKN (least processors at least depth) is at most p/2 for even p; no lower bound beyond the counting
  bound is stated. [H]

## Consequences for our work

1. No published nontrivial lower bound on RKN stage counts turned up here either; this agrees with the earlier
   (one-search) finding in NOTES Section 5.3. A lower bound that grows faster than p/2 from our cut-space method would
   be new as far as these sources go. [H]
2. Targets for comparison: S_RKN(8) <= 8 and S_RKN(10) <= 11 (Hairer 1977, 1982). A lower bound of 9 or more at
   order 8 would contradict H8, so the RKN analog of our counts must give at most 8 at order 8 and at most 11 at
   order 10 (if those methods are correct as stated). [H]
3. The depth bound order <= 2 x depth is the RKN analog of "depth >= p"; the RKN analog of P(p) could be studied with
   a counting argument; note that for RKN the first-level stages Y_i = y_n + c_i h y'_n differ for different c_i, so
   the count is s <= depth x processors (not 1 + (depth - 1) x processors as for RK). [H]

## Further papers worth getting

- E. Hairer, G. Wanner, *A theory for Nystrom methods*, Numer. Math. 25 (1975/76) 383-400, doi:10.1007/BF01396335
  (Crossref; issue dated 1975-12). Order conditions via Nystrom trees.
- E. Hairer, *Methodes de Nystrom pour l'equation differentielle y'' = f(x, y)*, Numer. Math. 27 (1976/77) 283-300,
  doi:10.1007/BF01396178 (Crossref; Sommeijer cites it as 1977). The 8-stage order-8 method; may discuss stage
  bounds.
- E. Hairer, *A one-step method of order 10 for y'' = f(x, y)*, IMA J. Numer. Anal. 2 (1982) 83-94,
  doi:10.1093/imanum/2.1.83 (Crossref). The 11-stage order-10 method; may discuss whether fewer stages are possible.
- M. P. Calvo, J. M. Sanz-Serna, *Order conditions for canonical Runge-Kutta-Nystrom methods*, BIT 32 (1992) 131-142,
  doi:10.1007/BF01995113 (Crossref; found while searching; lower priority).
