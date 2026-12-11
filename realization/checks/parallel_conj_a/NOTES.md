# Notes of checker A for `realization/parallel/conjecture/NOTES.md` (2026-12-11)

The check itself, with the verdict, is `CHECK.md`. Results (labels as there):

- [X] `s26_p10_d10_gbs246810_exact.txt` is GBS(2,4,6,8,10); classical order exactly 10 (1205 trees of order <= 10
  hold exactly, all 1842 of order 11 fail); depth 10; the header schedule is valid on 3 processors in 10 steps.
- [X]/[N] `s28_p10lin_d10_w333333333_gbs46810_k28.txt`: linear order 10 at the stored point to 7.1e-60 (exact
  evaluation), linear order 11 fails; BigFloat Gauss-Newton converges quadratically from it (7e-60, 2e-120, 2e-191)
  [N]; classical order 4; levels 1,3,...,3 (but a_21 = 2.9e-74, so it is numerically reducible to 27 stages).
- Remark P(10) vs P(9): right in substance; "does not contain" should be "need not contain" (GBS is a counterexample
  to the universal reading; RK4 and the 28-stage method are examples where it fails); label [H], not [P].
- **New [X]: P(9) <= 3 and P(11) <= 4** from GBS(2,...,2r) with the last stage of the longest chain removed and the
  weights solved again exactly (r = 5, 6; also works for r = 2, 3, 4). Methods in `methods/`. General r: [H], open.

Open: a proof that the truncated-GBS construction has order 2r-1 for every r; a literature search for it.
