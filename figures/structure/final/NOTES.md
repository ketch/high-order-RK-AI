# Structure of high-order Runge-Kutta methods: five figures

Date: 2026-12-08. Finished versions of five of twelve drafts (g04, g06, g08, g09, g10). The drafts are not in the repository, except the program `../g09_ranks.py`, which is used here. A page with explanations: `../README.md`.

## Notation

A, b, c: coefficients of a method with s stages and order p; C = diag(c). *Defect*: the stage vector of a tree, or of a product of trees, minus the polynomial in c that it approximates.
F_k: space spanned by the defects of all words w(A,C)1 of length at most k (linear problems y' = M(t)y). F^_k: the same for the rows b w(A,C). See `writeup/proof/short_proofs.tex`.
i' = s+1-i: stage number counted from the end.

## Figures and captions

Sources of the methods: order 9, S. Khashin (2009), digits refined by M. Moenius; order 10, M. Stepanov (2025); order 11, D. K. Zhang (RKResearch); all others: this project. The explicit methods of order 18 and higher use a linearized correction after M. Moenius (doi:10.5281/zenodo.24887326). Methods with the fewest stages in the README; those marked there as numerical are numerical here too.

**f04_orders.** *Order of every stage value alone (squares: agreement with the solution at c_i h for all problems) and of its best combination with earlier stages (circles: the largest j such that a combination that contains the stage annihilates F_j). Explicit methods of orders 23, 10, 16, 30 with 60, 15, 31, 102 stages.*
Status: that b annihilates F_(p-1) is the order condition. Plateaus at orders >= 18: by construction; from the marks on, the stages have the order K+1 of the dense output (one stage of weight 0 at order 18 has order 7 instead of 8), and Theorem E (`realization/nonlinear/build/NOTES.md`) needs p <= 2(K+1)+2. Plateaus at lower orders: observed.

**f06_excess.** *Stages above the lower bound, split at the cut k = floor(p/2): dim F_k above its proven minimum, dim F^_(p-1-k) above its minimum, and the rest. DIRK methods of order p+2 are drawn below explicit methods of order p.*
Status: the split is an identity; the minima are theorems; the numbers belong to these methods. The two ends are not equal in general: (columns, rows) = (7, 1) at order 20, (14, 8) at order 26. For even p the cut itself is not symmetric.
Observed: the excess of DIRK order p+2 equals that of explicit order p for p = 12 to 17; at p = 18, 19 it is 4, 5 against 6, 7. This proves nothing about shorter explicit methods.

**f08_equal_nodes.** *Stages with equal nodes in the explicit methods of orders 9 to 31, counted from the start and from the end.*
Status: if dim F_j = j-1 for j <= 4 (and p >= 8), then c_4 = c_5: Lemma "Opening" of `short_proofs.tex`, stated there for tableaux with the fewest stages. At the end the lemma applies to the reflected method if bA = b(1-C); this condition was not tested here. The exceptions 9, 10, 19, 20, 21 have dim F_4 = 4. Survey, 91 explicit files of order 8 or higher: dim F_4 = 3 in 46 files, dim F^_4 = 3 in 75 files, and the two nodes are equal in all these cases. At the end they were never equal otherwise; at the start they were in 5 files with dim F_4 = 4. At order 18 dim F_4 = 4, but c_4 = c_5 (seed of Cooper and Verner). Other pairs: partly repeated from the methods that the long ones contain (for example the last pair of the 19-stage method is 15, 16 at order 23); not all were explained. The DIRK methods have almost no equal nodes (one pair, at order 17). No pattern was found in the values of the nodes or the signs of the weights, but the search was short.

**f09_narrow.** *Rank of the block of (A; b) with rows > m and columns <= m: the number of combinations of the first m stages that the later stages and the result use. Top: order 23 with 60 stages. Bottom: the narrow place in the explicit methods of orders 18 to 31.*
K+1: degree of the dense output of the first part; w: number of its last stages ("marks", evaluations of order K+1); I = K-w.
Status: the rank is K+1 after the first part, and K+1-w = I+1 at the narrow place. The construction suggests these values; they were computed for all 14 methods, not proved. From order 19 on the narrow place is just before the w marks. At order 18 it is after stage 15, three stages before the end of the first part, and the rank does not grow at the last one.
Explicit methods of orders 10 to 17 and DIRK methods also have local minima (4 to 6; 5 after stage 16 at DIRK order 21; `cache/ranks.json`). What sets them was not found.

**f10_trees.** *Left: number of defects of products of trees with at most k vertices, the dimension of the space they span in the method of order 23 with 60 stages, and the proven minimum for k <= p/2. Right: two explicit methods with 19 stages; one has classical order 12, the other order 12 for linear problems only (classical order 6).*
Status: observation, not a theorem. All 35 methods, and all 116 files of full classical order in the survey (the two sets overlap): trees and words span spaces of the same dimension. For large k this is forced when dim F_k has the largest value that the order conditions allow. Of 10 files made for linear problems only, 9 have larger spaces for trees; the tenth (`s47_linear_p22.txt`) was tested only for k <= 19.

## Checks

`check_structure.py` (own reader, random words, Gram-Schmidt, power series; 132 digits) against the cached data of the programs of the drafts: **no disagreement for all 35 methods** (`check_structure_1.log` to `_6.log`, final version of the program). A zero must be 1e12 times smaller than every number counted as nonzero.
- Not independent: the coefficients of the classical methods (orders 4, 5, 6, 8) and the stage numbers in `common.PARTS` (from the notes).
- Spaces checked only for part of k, because 80 stored digits give no clear gap beyond: order 28 (columns k <= 14, rows k <= 13), order 31 (16, 15), rows at order 26 (21). All middle cuts are covered, and everything drawn in f04. Trees: orders 28, 30, 31 only for k <= 14, 15, 15.
- The thresholds were adjusted during the work: at first a gap of 1e6 was accepted, and at order 28, k = 15 this gave a wrong dimension for trees (44, less than the 45 of words). The limit was then raised to 1e12. At order 31 the threshold for the block ranks (1e-28) was between genuine values; it is now 1e-40 (1e-28 against 1e-79). Order 11 (35 digits) has its own threshold, 1e-14.

`survey.py`, `survey.txt`: 213 of 238 tableau files were processed; 87 of them were skipped (nearly all have double precision only), 25 large ones were not reached. Lines of the same method can occur twice (copies in `search/solutions/`).
`counterexample.py`: **inconclusive.** A random method of order 5 with 9 stages has dimension 7 for trees and words, the largest value possible there. More stages are needed for a real test.

## Files

`common.py`: methods, stage counts and bounds (read from README.md; it stops if a file is not the best method). `compute.py`: fills `cache/`. `figstyle.py`: look. `f*.py`: one script per figure. `../rkstruct.py`, `../style.py`, `../g09_ranks.py` and `../cache/` are used as well.
New record: change `FILES` and `PARTS`, then `python3 compute.py structure NAME`, `python3 compute.py ranks NAME`, `python3 check_structure.py NAME`, and the scripts f*.py. Some labels in f04 (19, 30 stages) and f08 (exceptions) are fixed text protected by assertions only in part.
Colors: blue and orange pass the palette validator of the dataviz skill; orange has contrast 2.88 on white, so labels or shapes are used in addition.

## Open

1. A method of full order in which trees span more than words, or a proof that there is none. 2. The narrow places of the DIRK methods and of orders up to 17. 3. The condition bA = b(1-C) for f08. 4. The remaining equal nodes. 5. Other cuts in f06.
