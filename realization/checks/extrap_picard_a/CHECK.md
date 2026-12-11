# Check A of `realization/parallel/extrap_picard/NOTES.md` (odd-step GBS, P(p) <= ceil(p/4) for odd p)

Date: 2026-12-11. Independent checker A (focus: the proof for all odd p). I did not read the note's programs
(`verify_odd.py`, `odd_gbs.py`, `poly_claim.py`, `skel.py`); all code here is my own. I did not coordinate with
checker B.

**Labels.** [P] proved (argument given or checked line by line), [X] exact computation over Q / in integers,
[Q] quoted with location, [H] judgment. Notation as in the note: p = order, r = (p+1)/2 for odd p, depth = number of
sequential f-evaluations, P(p) = least number of processors for classical order p with a schedule in p steps,
P(p, D) the same with D >= p steps, S_dep(p) = least number of stages at order p and depth p. Phi_n(t) = elementary
weight (B-series coefficient) on the rooted tree t of the midpoint value y_n after n steps of size H/n with Euler start,
gamma(t) the density of t, |t| its order, x = 1/n^2.

## Verdict

**Holds with corrections** (wording and a missing citation only, Section 7; no mathematical error found). The main theorem (odd-step GBS(1, 3, ..., p) is an explicit
RK method with (p^2+3)/4 stages, depth p, classical order exactly p, and a schedule in p steps on ceil((p+1)/4) =
ceil(p/4) processors, so P(p) <= ceil(p/4) for every odd p) is correct [P, resting on HNW I Theorem II.9.3 [Q]], and
my exact computations agree with it everywhere I tested. The consequences P(11) <= 3, P(15) <= 4, P(7) = 2,
S_dep(9) <= 21, S_dep(11) <= 31, S_dep(13) <= 43, S_dep(15) <= 57 and the depth trade-off hold.

## 1. The Gragg expansion for odd step numbers (the crux)

**What HNW say [Q].** E. Hairer, S. P. Norsett, G. Wanner, *Solving Ordinary Differential Equations I*, 2nd ed.,
Springer 1993, Section II.9, p. 231 (PDF page 245), "Asymptotic Expansion for Odd Indices", Theorem 9.3 (Gragg 1964):
for x = x0 + (2k+1)h the values of the Gragg algorithm (9.13a,b) (Euler start y_1 = y0 + h f(x0, y0), then
y_(i+1) = y_(i-1) + 2h f(x_i, y_i)) satisfy y(x) - y_h(x) = sum_(j=1..l) bhat_2j(x) h^(2j) + h^(2l+2) Bhat(x, h),
"where the coefficients bhat_2j(x) are in general different from those for even indices and bhat_2j(x0) != 0"
(read from the page image; the text layer of the PDF drops the "not"). The proof (p. 232) writes
2(y_h(x) - y(x)) through the expansions (9.17a,b) of u_(2h), v_(2h) at x - h and x + h (Stetter's one-step
reformulation (9.14)-(9.15), a symmetric method, so Theorem 8.10 gives even expansions for u and v) and observes
that the result is even in h. The hypotheses are those of Theorems 8.1 and 8.10 (f smooth enough; remainder bounded
for x0 <= x <= xend, 0 <= h <= h0).

**What this gives, and the parity question.** The coefficients bhat_2j(x) are functions of x only: one expansion for
all odd indices 2k+1 (k = 0, 1, 2, ...), and a different one (9.18) for even indices. k = 0 (n = 1, one Euler step) is
included: then x - h = x0, where u_(2h)(x0) = v_(2h)(x0) = y0 exactly. So extrapolation across n = 1, 3, 5, ... uses one
common expansion, as the note says; mixing parities would not work. The Euler start is the setting of the theorem
((9.13a)); no smoothing step is involved in Theorem 9.3 (it is about the raw y_(2k+1)). The note's quotation (theorem
number, page, the statement bhat_2j(x0) != 0) is accurate.

**Independent exact test [X]** (`expansion.py`). For the midpoint chain with Euler start and step H/n, the scaled
weights Z_k(t) = n^|t| Y_k(t) satisfy the integer recurrence Z_0 = 0, Z_1(t) = [t = single node],
Z_(k+1)(t) = Z_(k-1)(t) + 2 prod_(children c) Z_k(c), and Phi_n(t) = Z_n(t)/n^|t|. For every tree t of order q <= QMAX I
fitted, separately on odd n = 1, 3, ..., 2q+5 and on even n = 2, 4, ..., 2q+6 (q+3 values each), a polynomial in
x = 1/n^2 (constant term free) through the first deg+1 values, with deg = floor(q/2) (odd n) and floor((q-1)/2)
(even n), and required that it reproduce the remaining values and have constant term 1/gamma(t).

| QMAX | trees | result | where |
|---|---|---|---|
| 12 | 7 813 | all hold (odd and even) | `logs/expansion_q12.log` (laptop, 12 s) |
| 14 | 53 272 | all hold (odd and even) | `logs/expansion_q14.log` (workstation core 40) |

Also, at every order q the largest degree actually reached is exactly the bound (floor(q/2) on odd n, which is the
statement bhat_2j(x0) != 0: the term bhat_2j(x0+H)(H/n)^(2j) contributes to order q = 2j), and for all trees of even
order and most of odd order the odd-n polynomial differs from the even-n one (e.g. q = 11: 1809 of 1842 differ; q = 13: 12395 of 12486),
as HNW state. Negative controls, which must fail and do: degree bound lowered by one (every tree of order >= 2 fails, for q >= 3 in both parities),
and one series through n = 1, 2, 3, ... of mixed parity (fails from order 2 on)
(`logs/expansion_q8_control_lowdeg.log`, `_mixed.log`).

Consequence for p <= QMAX: E_n(t) = Phi_n(t) - 1/gamma(t) is a polynomial in 1/n^2 of degree <= floor(q/2) <= r-1 with
zero constant term for every tree with q <= 2r-1, so sum_n w_n E_n(t) = 0 for the h^2-extrapolation weights (which
annihilate n^(-2j), j = 1..r-1): order >= 2r-1. This agrees with the note's `poly_claim.py` statement (checked there to
q <= 11), reached here by separate code. [The finite fit is a proof for each tree only if one knows a priori that
Phi_n(t) on odd n is a polynomial in 1/n of degree <= q; I did not prove that, so this part is [X] evidence for the
structure, with the general proof resting on HNW.]

**The note's proof, line by line [P].** With l = r-1, step H/n for odd n, x = x0 + H:
y(x0+H) - y_n = sum_(j<=r-1) bhat_2j(x0+H)(H/n)^(2j) + (H/n)^(2r) Bhat(x0+H, H/n). Multiplying by w_n and summing
(sum w_n = 1, sum w_n n^(-2j) = 0 for 1 <= j <= r-1) cancels the j-terms exactly for every value of bhat_2j(x0+H), and
the remainder is O(H^(2r)) uniformly since Bhat is bounded for x in a compact interval and h <= h0. So the local error
of the extrapolated value is O(H^(p+1)) for every smooth f, i.e. classical order >= p (HNW I, Section II.2/II.3: order p
iff local error O(h^(p+1)), equivalently all order conditions through order p). Correct.

## 2. Order exactly p, via depth [P]

If the largest level of a stage is d-1, then (A^k 1)_i = 0 unless level(i) >= k, so b A^d 1 = 0 != 1/(d+1)! and the
tall tree of order d+1 fails: order <= depth (this is the Iserles-Norsett statement the note quotes; the one-line
argument suffices). The depth is p: chain n = 2r-1 has stages y_1, ..., y_(2r-2) at levels 1, ..., 2r-2 (y_k uses
f(y_(k-1))), and its output uses f(y_(2r-2)). My code computes levels from the sparsity of A: depth p for every stored
tableau, level sizes e.g. p = 13: 1, 6, 6, 5, 5, 4, 4, 3, 3, 2, 2, 1, 1 [X]. In all stored tableaux every tree of
order p+1 fails (not only the tall one) [X].

## 3. Stage count and schedule [P, X]

Chain n has the n-1 stages y_1..y_(n-1) (none for n = 1, whose y_1 = y0 + H f(y0) uses only stage 1). Stages:
1 + sum_(k=1..r-1) 2k = 1 + r(r-1) = (p^2+3)/4. Matches the files (3, 7, 13, 21, 31, 43, 57) [X].

McNaughton wrap-around for chains: lay the chains in a row and fill processor slots 1..D-1; a chain that does not fit
puts its *last* stages at the end of the current processor and its *first* stages at the start of the next one. The
two pieces are disjoint in time because a chain has <= D-1 stages, and the order inside the chain is kept (stage k of
a chain of length L <= D-1 that wraps with a head of h stages sits at slot k <= h, or at slot D-1-L+k >= k). Chain
stages depend only on earlier stages of their chain and on stage 1, so the schedule is valid on ceil(T/(D-1))
processors, T = number of non-root stages. (The order of the wrapped pieces matters: wrapping the other way round
breaks the precedence; the note cites `../../checks/literature_a/CHECK.md`, Section 3 for the proof; my argument is the
one just given.) For D = p = 2r-1: T = r(r-1), D-1 = 2(r-1), so ceil(r/2) processors; for odd p,
ceil((p+1)/4) = ceil(p/4) (p = 4m+1 and p = 4m+3 both give m+1). [P]

[X] (`check_tableau.py`): the schedule printed in each file header is valid (stage 1 at step 0, every other stage at a
step in 1..p-1 after all stages it depends on, at most ceil(r/2) per step), and my own wrap-around schedule is valid on
ceil(r/2) processors, for p = 3, 5, 7, 9, 11, 13 (laptop) and 15 (workstation). Widths, p = 11: 3 in each of the 10
steps; p = 13: 4,4,4,4,4,4,3,...,3; p = 15: 4 in each of the 14 steps.

## 4. Depth trade-off [P, X]

For D >= p the same chains (longest chain 2r-1 for GBS(2,...,2r), p = 2r; 2r-2 for odd-step, p = 2r-1; both <= D-1)
fit D-1 slots per processor, so P(p, D) <= ceil(T/(D-1)) with T = r^2 (GBS) and T = r(r-1) (odd-step). Correct
(for p = 1 the odd formula gives 0; read it as max(1, ...)). `tradeoff.py` builds the wrap-around schedule and checks
validity and width for r = 1..12, D = p..p+12, both families (299 cases, all valid) [X].

## 5. Stored tableaux, own exact order check [X]

`check_tableau.py FILE R`: (i) rebuilds the tableau from the construction with my own code (extrapolation weights from
the Vandermonde system in 1/n^2, solved in Fractions, cross-checked against the product formula
w_n = prod_(m != n) n^2/(n^2-m^2)) and compares entry by entry with the file: identical for all seven files;
(ii) order conditions b . Psi(t) = 1/gamma(t) for every tree of order <= p+1, in integer arithmetic (A scaled by the lcm
of its denominators, b by the lcm of its denominators), and for p <= 11 also in plain Fraction arithmetic.
Trees: own generator (`rtrees.py`), counts checked against OEIS A000081 through order 14.

| file (`../../parallel/extrap_picard/methods/`) | stages | all trees of order <= p hold | order p+1 trees failing | log |
|---|---|---|---|---|
| `s3_p3_d3_oddgbs3_exact.txt` | 3 | yes (4) | 4 of 4 | `logs/check_s3_p3_d3_oddgbs3.log` |
| `s7_p5_d5_oddgbs3_5_exact.txt` | 7 | yes (17) | 20 of 20 | `logs/check_s7_p5_d5_oddgbs3_5.log` |
| `s13_p7_d7_oddgbs3_5_7_exact.txt` | 13 | yes (85) | 115 of 115 | `logs/check_s13_p7_d7_oddgbs3_5_7.log` |
| `s21_p9_d9_oddgbs3_5_7_9_exact.txt` | 21 | yes (486) | 719 of 719 | `logs/check_p9.log` |
| `s31_p11_d11_oddgbs3_5_7_9_11_exact.txt` | 31 | yes (3 047) | 4 766 of 4 766 | `logs/check_s31_p11_d11_oddgbs3_5_7_9_11.log` |
| `s43_p13_d13_oddgbs3_5_7_9_11_13_exact.txt` | 43 | yes (20 299) | 32 973 of 32 973 | `logs/check_p13.log` |
| `s57_p15_d15_oddgbs3_5_7_9_11_13_15_exact.txt` | 57 | yes (141 083) | 235 381 of 235 381 | `logs/check_p15.log` (workstation core 42) |

Controls (`controls.py`, `logs/controls.log`): positive: RK4 (order 4, all 9 trees of order 5 fail), GBS(2,4,6) built
by the control code (order 6), the stored truncated GBS order-9 tableau of `../parallel_conj_a/methods/` (order 9, all
719 order-10 trees fail); negative: the p = 9 file with b_5 changed by 10^-6 (fails from order 1), odd-step
n = 1..9 with h-weights instead of h^2-weights (order 5 only). All as expected. The note's p = 7 example weights
(841/11520, 243/2560, -3125/4608, 16807/23040) are correct [X].

## 6. Records and P(7) = 2

- P(7) = 2: upper bound from the 13-stage p = 7 tableau on 2 processors [X, checked here]. Lower bound P(p) >= 2 for
  p >= 5: a schedule in p steps on one processor has at most 1 + (p-1) = p stages, and no explicit p-stage method has
  order p >= 5 (Butcher's barrier [Q, e.g. HNW I, Section II.5]); recorded in `../../parallel/NOTES.md`, Section 4
  ("(S(p)-1)/(p-1) already gives for p >= 5"). So P(7) = 2 is exact [X + P, resting on the quoted barrier]. The note
  states the lower bound but not its source; it should cite it.
- Previous records quoted in the note's tables: P(7) <= 2 numerical only (FINDINGS 169; `../../parallel/NOTES2.md`
  Section 6 records the correction "the upper bound P(7) <= 2 is also numerical only"); P(9) <= 3 [X] and
  P(11) <= 4 [X] from truncated GBS (FINDINGS 201); P(13) <= 4 and P(15) <= 5 [X, one check each] (FINDINGS 201, from
  `../../parallel/truncgbs_check/`); P(10) <= 3 from GBS(2,...,10) (`../../parallel/conjecture/NOTES.md` item 2);
  P(12), P(14), P(16) <= floor(p/4)+1 = 4, 4, 5 from GBS [P]. S_dep(9): "between 13 and 24" (`NOTES2.md` Section 6,
  the 24-stage method of FINDINGS 179), so 21 is an improvement; truncated GBS gives 25, 36, 49, 64 at p = 9, 11, 13,
  15. All values in the note's tables agree with these sources.
- Consequences [X for the stated p, via the tableaux checked above]: P(11) <= 3 (31 stages), P(15) <= 4 (57 stages),
  S_dep(9) <= 21, S_dep(11) <= 31, S_dep(13) <= 43, S_dep(15) <= 57. (These are upper bounds; whether some published
  high-order method already has depth p with fewer stages was not examined [H: unlikely, since published methods of
  these orders are close to sequential].)

## 7. Corrections and remarks

1. (Wording.) Section 2, last sentence: "For odd n they do not, which is why HNW call the odd-index expansion 'of no
   practical importance'". HNW give no reason; they say it is "of no practical importance for the numerical algorithm
   described above" (which uses even n with or without smoothing). The causal "which is why" is the note's
   interpretation and should be marked [H] or dropped.
2. (Source.) The lower bound P(p) >= 2 for p >= 5 used for P(7) = 2 should cite its argument (counting s <= 1 + P(p-1)
   with Butcher's p-stage barrier, `../NOTES.md` Section 4).
3. (Minor.) "ceil(r(r-1)/(2r-2)) = ceil(r/2)" and the trade-off formula need r >= 2 (p >= 3); p = 1 is trivial.
4. (Remark, not an error.) The finite exact checks (the note's `poly_claim.py` and my `expansion.py`) confirm the
   structure of the expansion, but the proof for all odd p rests on HNW Theorem II.9.3, whose printed proof is short
   ("the whole expression becomes symmetric in h"). I checked the logic of that proof and find it sound; Gragg's
   original (thesis, UCLA 1964) was not read.

## 8. Files and reproduction

`rtrees.py` (trees), `expansion.py QMAX [lowdeg|mixed]` (expansion structure and its negative controls),
`check_tableau.py FILE R [--fraction]` (rebuild, exact order check, depth, schedules), `controls.py`, `tradeoff.py`;
`logs/`. Laptop runs take seconds (q = 12 expansion: 12 s; p = 13 tableau: 7 s). Workstation (cores 40 and 42,
`ulimit -v` 16 GB, `nohup setsid taskset`): `expansion.py 14` (core 40, about 3.5 min, resident memory about 110 MB when polled; peak not measured) and
`check_tableau.py` on the p = 15 file (core 42, about 5.5 min; peak memory not measured, under the 16 GB cap); logs copied to `logs/`. No jobs left running.
