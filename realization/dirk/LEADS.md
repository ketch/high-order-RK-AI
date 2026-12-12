# Diagonally implicit methods: questions, known results, leads

Supervisor, 2026-12-08. User's request: "address all the same questions but for DIRK methods. A good starting point is to look at DK Zhang's results obtained so far for DIRKs."
**Everything under "Leads" is unchecked.** Notation: `writeup/proof/short_proofs.tex`, `../superlinear/PROOF.md`, `../growth/PROOF.md`, `../nonlinear/PROOF.md`.

**Current status (2026-12-12):** several questions and leads below were answered later. Lead 2 (p^{3/2} lower bound for all DIRK methods): proved, FINDINGS 58 (`lower/NOTES.md`, Theorem 9). Leads 3 and 7 (invertible diagonal and SDIRK need order p^2 stages): FINDINGS 57 (`upper/NOTES.md`). Questions 1-3: FINDINGS 57, 58, 70, 75, 157, 165; current DIRK bounds and methods: `../../README.md`. Footnote (*): Zhang's real 11-stage DIRK method of order 10 was rebuilt, and all 1205 trees hold numerically (FINDINGS 59). The note on explicit methods at the end of the next section is the state of 2026-12-08; our best explicit methods now have 25, 31 and 47 stages at orders 14, 16 and 20 (FINDINGS 74, 137, 146).

Classes: *DIRK*: A lower triangular, any diagonal (zeros allowed). *Invertible DIRK*: all a_ii != 0. *SDIRK*: all a_ii = gamma != 0. *EDIRK-type*: some a_ii = 0.

## The questions (as for explicit methods)

1. Exact minimal stage numbers at low orders, with short proofs, if possible from the caterpillar conditions (linear problems y' = M(t)y) and over every field of characteristic 0.
2. Better lower bounds at moderate orders (analogue of 5q-11, 5q-8).
3. The growth rate: lower bound with constant, for linear and nonlinear problems.
4. Constructions with few stages, for linear problems and for nonlinear problems, with constants, and tables at moderate orders.
5. Do linear and nonlinear problems need the same number of stages?

## Zhang's results (repository `dzhang314/RKResearch`, revision c225b7b0, read 2026-12-08; AI-generated, not peer reviewed, not checked here; files `ai-generated/lower-bounds/README.md`, `ai-generated/upper-bounds/README.md`)

| order | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| DIRK lower, char. 0 | 1 | 1 | 2 | 3 | 4 | 5 | 7 | 8 | 10 | 11 | 13 | 15 | 18 | 19 | 21 | 22 | 24 | 25 | 27 | 29 |
| DIRK lower, reals (if different) | | | | | | | | | | | | | | 20 | | | | | | |
| DIRK upper | 1 | 1 | 2 | 3 | 4 | 5 | 7 | 8 | 10 | 12 (*) | 14 | 15 | 18 | 21 | 24 | 27 | 30 | 34 | 38 | 42 |
| SDIRK lower, char. 0 | 1 | 1 | 2 | 3 | 5 | 7 | 9 | 11 | 13 | 15 | 18 | 21 | 25 | 28 | 32 | 36 | 41 | 45 | 50 | 55 |
| SDIRK upper | 1 | 1 | 2 | 3 | 5 | 7 | 9 | 11 | 13 | 17 | 20 | 23 | 26 | 30 | 34 | 38 | 43 | 48 | 54 | 59 |
| ERK upper | 1 | 2 | 3 | 4 | 6 | 7 | 9 | 11 | 13 | 15 | 17 | 20 | 23 | 26 | 31 | 34 | 38 | 42 | 46 | 51 |

(*) The lower-bound page says that the real minimum at order 10 is exactly 11 and that rational methods need 12. This has to be clarified.
General DIRK lower bound there, over every commutative ring: p + floor((p-1)/2) - 2 for p >= 12. His lower bounds use all rooted trees. Stability is not considered, as in our work.
**Note for our explicit results:** his table of explicit methods up to order 20 (26 at 14, 34 at 16, 51 at 20) has fewer stages than our constructions there (29, 37, 55).

## Leads

1. **The lemma on CA - AC = A^2 survives.** Let C be diagonalizable and A arbitrary on a finite-dimensional space over a field of characteristic 0, CA - AC = A^2. Then tr A^{m+2} = tr(A^m(CA-AC)) = 0 for all m >= 0, so A is nilpotent, and then A^2 = 0 as before.
2. **Superlinear lower bound for all DIRK methods.** In `../superlinear/PROOF.md` strict triangularity is used only to have A nilpotent on a block. So j+1 <= delta^2 + 3 delta + 1 should hold for DIRK, with the same leading term (1/(3 sqrt2)) p^{3/2}. Check uniqueness of polynomials: c_1 = 0 is no longer available, so 2k <= p-1 is needed for columns too. (The check of Moenius's preprint, `../checks/moenius/CHECK.md`, Section 4, has the same conclusion for the argument there.)
3. **Quadratic lower bound if A is invertible.** The eigenvalues of A on the quotient T of a block are diagonal entries a_ii of stages in the block. A is nilpotent on T. So if all a_ii != 0, then T = 0: *no element of D_j lies in a block*, and j+1 = |D_j| <= |N_F| <= delta. Hence d_{j+2} - d_j >= j+1, d_k >= about k^2/4, and **invertible DIRK methods, in particular SDIRK, need at least about p^2/8 stages**. At p = 20 this is near Zhang's SDIRK values (55 to 59).
   In general D_j in a block consists of stages with a_ii = 0. So the number of stages with zero diagonal matters: find the best lower bound in terms of both kinds.
   Is p^2/8 the right leading term for SDIRK and for invertible DIRK? Find matching constructions (extrapolation of the implicit midpoint rule or of the implicit Euler method, diagonally implicit collocation-like methods, joining).
4. **One-step growth.** Lemma 1 of `../growth/PROOF.md`: if y in F_k has the last pivot tau, then (A - a_tau,tau)y and (C - c_tau)y are in F_{k+1} and start later. A row u with uA = kappa u, uC = lambda u, orthogonal to F_3: from 2AC eta - C^2 eta and 3AC^2 eta - C^3 eta one gets u C eta = 0, and then kappa u eta = lambda u eta = 0. So such a row is zero unless kappa = lambda = 0 (a stage that is explicit with node 0). There are again several types: with or without such a first stage, and the same at the other end.
   Then redo Lemma 2: rows r_1, r_2, r_3, r_4 with r_iA = a_{ii} r_i + ..., and recurrences for the moments with two parameters per stage. Which growth per degree can be proved for DIRK (two from degree 5 on, as for explicit methods, or less)? What does it give for the stage count, compared with Zhang's table (29 at p = 20)?
   For invertible DIRK the growth should be much larger (lead 3).
5. **Low orders.** The count of `short_proofs.tex`, Section 3, for DIRK: which of 1,1,2,3,4,5,7,8,10,11 (or 12),13,15,18 does it give, from caterpillar conditions only? The special openings (Sections 5 to 9) have analogues: the first stages of an optimal DIRK method.
6. **Constructions.** A DIRK method may use explicit stages, so S_DIRK(p) <= a(p) <= (2/3)p^{3/2} + 4p. Does an implicit diagonal help for large p? Lemma "adding a stage" with a diagonal entry: the new row r satisfies r(A - kappa) = g and r(C - x) = -a with old rows g, a, so the functional nu must satisfy nu((J-kappa)f) and nu((t-x)f) available. One more free parameter per stage. In blocks without new pivots it must be zero (lead 1), so the asymptotic constant may or may not improve.
   At moderate orders implicit stages do help: Zhang's DIRK counts are lower than the explicit ones by 5 to 9 at p = 12 to 20. Find systematic constructions: stage-order arguments, joining (Theorem 2 of `../quadratic/construct/NOTES.md` should hold for lower triangular matrices without change), compression.
   Nonlinear problems: the lift and the endpoint correction (`../nonlinear/PROOF.md`) with implicit stages.
7. **Are implicit stages with equal diagonal entries (SDIRK) really more expensive?** Lead 3 says yes: exponent 2 instead of 3/2. If this is right, it is the most interesting new statement here.
