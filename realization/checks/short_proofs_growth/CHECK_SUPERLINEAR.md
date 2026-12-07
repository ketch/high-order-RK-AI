# Check of "Faster than linear growth" (sec:superlinear) in `writeup/proof/short_proofs.tex`

Date: 2026-12-07. Checked by an AI agent that did not write the section. I read the LaTeX text and rederived it by hand first, and compared it with
`realization/superlinear/PROOF.md` and `realization/checks/superlinear/CHECK.md` afterwards. Lines (L) refer to the version with 1177 lines.

## Verdict

**thm:super and cor:super are correct, with complete proofs.** Three entries of the table (L1064) do not follow from the two results named there, and
the remark at L1036 claims more than the section proves.

## What was checked (by hand; "script" = `python3 check_superlinear.py`, under 1 s, exact)

| Part | Result |
|---|---|
| lem:square | correct; uses characteristic 0 |
| Rows, h != 0 | correct. Only strict triangularity, diagonal D, tJ - Jt = J^2 and unique polynomials are used; lem:sep needs 2(j+2) <= p-1 and not h = 0 |
| Pivots, eq:gamma | correct; Gamma_i has i+1 elements for i = j, j+1, j+2 |
| Step 2 | correct. Pivots of E_j, E_{j+1}, E_{j+2} are nested, so R_{j+1} = R too. Every element of R comes from some x in E_j^{>s}, so the relation holds on all of T. R and G are invariant under a diagonal matrix, so C is diagonalizable on T with eigenvalues in K |
| Step 3 | correct; y exists because G is also the restriction of F_{j+2}^{>s} |
| Step 4, identification of T | correct: x in E_i^{>s} restricts into G exactly when its polynomial is in P_i^{>s'}; compatible with the inclusions in i |
| Step 4, orders of vanishing | correct, also for lambda = 0 (order >= m+1) and T = 0 |
| Step 4, count | correct; empty blocks give 0 <= max(f-1,0) |
| Step 5 | correct. Gamma_j contains exactly the a stages new for F only; stages new for both are not in Gamma_j. The maximum (a+1)(delta+1) agrees with enumeration of all orders for delta <= 4 (script) |
| cor:super | correct: floor(k/2) terms, 2k <= p for F_q, 2k <= p-1 for F-hat_{p-1-q}, k >= 2 needs q >= 3; constant 1/(3 sqrt 2) = 0.2357; compared with the sums for p <= 3000 (script; every p up to 600, then multiples of 100) |
| p(p-1)/2+1 stages for extrapolation | correct (steps 1..p, shared first stage) |
| Steps 1-5 on examples | Euler extrapolation, p = 6, 8, 10, 12, 13, columns and rows (h != 0); two 14-stage tableaux of order 10 (script). No violation. Here j <= 4, so this says little about large j |
| Remark at the end of the section; first paragraph of "Remarks" | correct |

## Errors

1. **L1064, table.** From lem:two and thm:super (with cor:surplus and lem:growth as start) the entries for p = 200, 500, 1000 are **699, 2669, 7487**, not 701, 2673, 7494. The printed
   numbers also use the single-step result d_{k+1} >= d_k + g for k >= 6g^2+g-1 (Theorem 2 of `superlinear/general/NOTES.md`; `checks/superlinear/table.py` includes it as `g_min`), which is not
   in the LaTeX text. The script reproduces both rows. The entries for 60, 80, 100 and "order 62" are right either way. PROOF.md describes its table in the same incomplete way.
2. **L1036, remark in sec:higher.** "dim F_{k+1} - dim F_k becomes arbitrarily large" is not proved in sec:superlinear, which treats two degrees at a time. (It is Theorem 2 of NOTES.md, which I did not check.) Proposed:
   "For large $k$ and $p$, with $2(k+2)\le p$, more is true: $\dim F_{k+2}-\dim F_k$ becomes arbitrarily large, ..."

## Unclear places, with proposed wording

3. L150: "the number of new columns must itself increase with the degree" -> "the number of new columns that appear when the degree increases by two must itself grow with the degree".
4. L1101, blocks: add "There is one block before the first new stage and one after each new stage, and new stages belong to no block."
5. L1118: before "Taking polynomials identifies T", add "A column in $E_i^{>s}$ restricts to an element of $G$ if and only if it differs by a column in $F_i^{>s}$ from one in $E_i^{>s'}$, that is, if its polynomial is in $\PP_i^{>s'}$."
6. L1131, why this order is best: add "Indeed, after $i$ of the $a+\delta+2$ new stages $f$ is at most $2+i$, at most $a+2$ and at most the number of new stages that remain, and this order attains the smallest of the three every time."
7. L1044: delta already denotes the column Az-Dz in sec:higher. Say "in this section", or use another letter. L1082: add "(with $D$ in place of $C$)" for the transposed tableau.

## Not checked

Theorem 2 of NOTES.md; the incomplete new text at L57-L103; other sections beyond the earlier CHECK.md; any example with large j.
