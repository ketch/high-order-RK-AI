# Notes: second exact computation of the order of u at the IIβ Newton records zeroX12 and inf4

Checker for the realization supervisor, 2026-12-14. Results and verdicts: `CHECK.md`. Labels: [X] exact computation
(over Q or a number field), [P] our own argument, [Q] quoted, [N] numerical.

## Notation

As in `realization/checks/cgpt_o14_round10_b/NOTES.md`: k, X are the coordinates of the moving curve C(k, X) of the IIβ
source (written ϰ, χ in the write-up), D the double node (Ω_2), u the common denominator of T = t(D)/u(D),
s = sg(D)/u(D), beta = bb(D)/u(D) (written υ in `writeup/order14/sections/sec7_iib.tex`). A place is given by a leaf of
an exact Newton-Puiseux tree; v is its local parameter, v(.) the order in v, e the ramification index, L the leaf
field (degree d over Q; the d embeddings of L give d conjugate places). For a series x, absprec(x) = the order up to
which x is known (x = known terms + O(v^absprec)). Path strings (round10_b's notation, `puiseux.jl`): each step
"n/e d{deg} m{mu}" is an edge of slope n/e whose root has multiplicity mu, and {deg} is the **absolute** degree over Q
of the field after adjoining the edge root.

## Question

Table `tab:iib-special` (lemma `lem:iib-special`) needs v(u) at every Newton record. Round10_b (FINDINGS 240) had only
lower bounds at zeroX12 (u >= 12) and inf4 (u >= -56); o14_iib_newton19 (FINDINGS 262) gave 12 and -54. This folder
gives a second exact team value, with round10_b's own code (not newton19's; newton19's code and logs were not read; its
CHECK.md rows for these two records were read only after our values were final).

## Why round10_b had only lower bounds

`branch10.jl` tries the relative precisions in SERIES in turn and stops as soon as v(h) and v(tau) are determined; u
was not part of that test. At zeroX12 it stopped at precision 20 (u known only to absprec 12), at inf4 at precision 40
(u zero to absprec -56). Nothing else was wrong: raising the precision suffices.

## Method

`code/branch10u.jl` = round10_b's `code/branch10.jl` plus three additions (diff: `code/branch10u.diff`); every other
file is round10_b's code unchanged (SHA-256 identical to the repository copies), and the curve `data/C.txt` is the
same file (SHA-256 46ae311d...).

1. `REQU=1`: a precision counts as sufficient only if u is determined too. `ALLPREC=1`: run every listed precision.
2. `UDETAIL` line: order, absprec and the exact leading coefficient (an element of L) of u = upoly(k, X, D); the
   Cramer numerators t, sg, bb; and the checks t - T u, sg - s u, bb - beta u = 0 to their absprec (T, s, beta come
   from `solve_Tsb`, a separate computation, so this cross-checks the series of u).
3. `UCERT` line, a certificate for the root D. In round10_b's code D is obtained by Newton iterations on the node cubic
   (`ps_roots`), whose tracked precision says how accurately the iterates were computed, not how close they are to a
   root. We certify this a posteriori [P]: with f(D) = B.E(k, X, D) (the cubic, times its D-content) and
   g(y) = f(D + y) = sum_j g_j y^j, g_j computed with tracked precision, if v(g_0) >= A0, v(g_1) = w and
   v(g_j) + (j - 1)(A0 - w) > w for j = 2, 3, then the lower Newton polygon of g shows that exactly one root y* of g has
   v(y*) >= d0 = A0 - w (the minimum of v(g_j) + j d0 is A0, reached last at j = 1). So the true root is
   D* = D + O(v^d0). Then u is re-evaluated at D truncated to absolute precision d0; by the precision tracking of
   `ps.jl` (sums: minimum absprec; products: minimum relative precision; inverse: same relative precision; rational
   constants carried as exact to full relative precision) the result equals u(k, X, D*) to its reported absprec.
4. Exactness of the inputs (round10_b's code, used there for its 64 exact records): the curve C is exact over Z; the
   Taylor table at the base point and the Newton-Puiseux tree are computed exactly in number fields; the leaf series W
   is iterated until G(W) = 0 exactly modulo v^N (unique since the leaf is a simple root); k(v), X(v) are formed from W
   with tracked precision.

A value v(u) = m is certified [X] when the u(D*) series has its first coefficient at v^m, that coefficient is a nonzero
element of L (exact test in Nemo; nonzero in L means nonzero under every embedding, so the order is m at each of the d
conjugate places), and absprec > m.

## Runs (workstation, Julia 1.10, Nemo as in round10_b's environment, single-threaded, 32 GB cap)

Same tree parameters as round10_b (`jobs/j21`-`j29`), restricted in the series stage to the target leaf and one
control leaf at the same base:

    PRUNEDEG=12 SCAP=150 SERIES=20,80,160 MAXDEG=12 REQU=1 ALLPREC=1 \
      julia --project=env code/branch10u.jl zeroX 0,1 5/4 421 "1/1d1m42 2/3d2m1;1/1d1m42 3/5d1m1"
    PRUNEDEG=12 SCAP=400 SERIES=40,80,160 MAXDEG=12 REQU=1 ALLPREC=1 \
      julia --project=env code/branch10u.jl inf inf inf 421 "1/1d1m78 1/1d6m6 1/6d6m1;2/3d1m1"

launched with `code/launch.sh` (work folder with round10_b's `code/`, `env/` and `data/C.txt`). Logs: `logs/zeroX.log`,
`logs/inf.log` (home paths replaced by ~/; the inf log is a snapshot taken while its precision-160 stage was still
running).

## Results (details and controls in CHECK.md)

- zeroX12 (leaf `1/1d1m42 2/3d2m1`, e = 3, d = 2): **v(u) = 12** at each of the 2 places [X]; certified at precisions
  80 and 160 with the same exact leading coefficient.
- inf4 (leaf `1/1d1m78 1/1d6m6 1/6d6m1`, e = 6, d = 6): **v(u) = -54** at each of the 6 places [X]; certified at
  precision 80 (u(D*) known to absprec -16). Precision 160 was still running when this was written.
- Both agree with ChatGPT's values [Q: `cgpt/order14-24/bb/round10/checks.log` lines 74, 135] and with
  o14_iib_newton19 [Q: its CHECK.md rows zeroX12, inf4].

## Costs

zeroX run: 1 h 13 min wall, peak resident memory 7.4 GB (tree 271 s; zeroX13 at precisions 80/160: 143/1028 s;
zeroX12 at 20/80/160: 9/386/2547 s). inf run: tree 307 s; inf1 at 40/80/160: 28/168/1942 s; inf4 at 40/80:
199/1753 s; resident memory 7.3 GB after 2 h (precision-160 stage of inf4 still running).

## Open

- The precision-160 result for inf4 (a repeat, not needed for the certificate; see CHECK.md).
