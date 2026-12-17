# Check: ChatGPT's exact description of the 22-stage order-13 method (`cgpt/order13-exact/`)

Date: 2026-12-17. Checker: the realization supervisor. Labels: [X] exact computation, [I] ball arithmetic,
[N] numerical, [Q] quoted. No code from `cgpt/` was run or imported; the scripts here are my own. Not peer reviewed.

**Claim (ChatGPT, `cgpt/order13-exact/README.md`).** The archived 22-stage method of order 13
(`search/solutions/s22_p13_realization_first.txt`, FINDINGS 71) is described exactly by a straight-line rational
circuit (`rk13_22_exact.txt`). The circuit has seven inputs:
- a = c4, x6, x8, x10, x11, h6 = 1 - c17 and h9 = 1 - c14;
- they form the unique common zero of seven circuit outputs eq1..eq7 in a box of width 2^-277;
- the two free parameters are fixed at c2/c5 = 1/3 and r2 = 185957/500000.

This reduces the 17 equations of the original certificate (`realization/checks/order13_nonlinear/CHECK.md`) to
seven; in particular the scale C is rational in the left data. Uniqueness in the box is shown by a Krawczyk test.
Order 13 comes from the original certificate, transferred along this one-way reduction. The degree of the
coefficient field is not determined.

## Checks

| Check | Script | Result |
|---|---|---|
| Newton on eq1..eq7 at 160 digits, from the center of the box | `eval13.py` | max abs eq at the root 1.9e-149; all seven coordinates inside their intervals; smallest singular value of the Jacobian (finite differences) about 4.8e-7, so the zero is simple [N] |
| Tableau from the circuit against the archive | `eval13.py` | the 232 archived entries agree to 3.6e-105, about the archive's own accuracy; the `c` outputs equal the row sums of A; max abs a_ij = 119291.29 [N] (`logs/eval13.log`) |
| All 20299 rooted trees through order 13 at that tableau, own code | `alltrees_num.py` | largest residual 7.2e-139 [N] (`logs/alltrees_num.log`) |
| Order-14 star tree | inline in `logs/star14.log` | sum b c^13 - 1/14 = -4.763058112822269e-7, as ChatGPT states [N] |

**Not checked by me:**
- the derivation of the seven-equation reduction (README steps 1-4);
- ChatGPT's Krawczyk test and its rerun of the original certificate (271 nonzero quantities).

## Verdict

The circuit describes the archived order-13 method; the agreement is as good as the archive's accuracy [N]. It is
an exact implicit description, but **it does not remove interval arithmetic**:
- the zero is identified by a Krawczyk test;
- order 13 still rests on the ball-arithmetic certificate of FINDINGS 71;
- no defining polynomials are given, so there is no field arithmetic, and spancheck cannot check it.

New and useful: the reduction from 17 equations to 7, and the scale C as a rational function of the left data,
which removes the choice between the two roots of a quadratic.

Files: `eval13.py CIRCUIT ARCHIVE OUT DPS`, `alltrees_num.py TABLEAU P STAGES`, and `logs/`.
