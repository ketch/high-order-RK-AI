# Cost of evaluating the order conditions at orders 11 and 12 (2026-12-03)

**Question.** The fast evaluators were tuned at (13, 9), which has 486 conditions. Here they are timed at
orders 11 and 12, which have 3047 and 7813 conditions. Methods compared:
- residual only;
- residual + Jacobian;
- gradient $J^Tr$.

**Setup.** Workstation (AMD Threadripper 7980X), physical cores 4–7, with their sibling threads 68–71 left
idle. Each process is single-threaded. Four jobs ran at a time, each capped at 12 GB.
- Point: $x_i = 0.4\sin(1+i)$, the same in every implementation.
- Residual: weighted, $\gamma(t)\,b\cdot\Phi(t)-1$.
- Jacobian: with respect to all of $x$ (strict lower $A$, then $b$), so $n = s(s+1)/2$ columns.

Every Jacobian agrees with `search/rkjit.TriJac` to $\le 7\times10^{-16}$ relative error, or has the same
checksums ($\sum J$, $\sum J^2$).

## Results (ms per call)

| | (18,11) | (21,11) | (20,12) | (24,12) |
|---|---|---|---|---|
| conditions $N$ × unknowns $n$ | 3047 × 171 | 3047 × 231 | 7813 × 210 | 7813 × 300 |
| **residual only** | | | | |
| `rkjit.residual_fn` (numba) | 0.11 | 0.21 | 0.58 | 0.49 |
| Julia `resonly!` (structured_ns) | 0.15 | 0.26 | 0.95 | 0.60 |
| JAX (`rkorder`) | 1.25 | 1.26 | 5.1 | 3.5 |
| **residual + Jacobian** | | | | |
| `rkjit.TriJac` (numba, forward mode, dP for every tree) | 11.1–11.4 | 16.5–17.7 | 39–55 | 60–67 |
| `rkjit2.TriJacSlots` (numba, dP buffers reused) | 3.7–3.8 | 6.1–6.2 | 17.7–34.7 | 36–38 |
| **`rkjit2.TriJacRev` (numba, reverse mode per tree)** | **2.9** | **3.7** | **10.7** | **14.1** |
| Julia `kernel!` (`trijac_kernel.jl`, used by structured_ns) | 15.5–33.8 | 21.9–36.4 | 51–134 | 83–90 |
| Julia `kernel_slots!` (`trijac_slots.jl`) | 6.2 | 11.1 | 33.4 | 51.1 |
| **Julia `kernel_rev!` (`trijac_slots.jl`)** | **4.5** | **5.5** | **15.2** | **18.8** |
| JAX `jacfwd` | 153 | 100 | 256 | 273 |
| **gradient $J^Tr$** | | | | |
| `TriJac` then `J.T @ r` | 11.5 | 16.1 | 63 | 87 |
| `rkfast.Evaluator.cost_gradient` (numpy adjoint) | 3.6 | 4.6 | 26 | 18 |
| **`rkjit2.Grad` (numba adjoint, no J)** | **0.36** | **0.51** | **1.9** | **1.5** |
| **linear algebra on the full $J$ (numpy/OpenBLAS, 1 thread)** | | | | |
| $J^TJ$ | 2.7 | 4.6 | 19 | 19 |
| QR ($R$ only, LAPACK) | 17 | 24 | 99 | 96 |
| Julia `syrk` $J^TJ$ | 4.7 | 4.5 | 26 | 18 |

Notes:
- **Ranges** are from separate runs. The forward-mode kernels vary most. They stream the whole dP array
  (0.1–0.4 GB) on every call, so they are limited by memory bandwidth, and they slow down when other
  memory-heavy jobs run at the same time. For example, Julia `kernel!` at (18,11) took 33.8 ms next to
  other forward-mode kernels and 15.5 ms next to the cache-resident ones. In a search with dozens of
  parallel workers this effect is likely to matter more. That is an inference; I did not measure it
  with dozens of workers.
- **Setup:** about 1–4 s for numba and Julia (table and compilation). JAX took 30 s to compile the residual
  and 2.5–10 min to compile the Jacobian, with peak RSS 1.5–3.7 GB.
- **Memory:**
  - `rkjit` dP is $n_{\text{entries}}\times s\times s(s-1)/2$ doubles: 0.06 GB at (18,11), 0.41 GB at (24,12).
  - The reused buffers need 403 of 3047 slots at order 11 and 932 of 7813 at order 12, so dP is 7.6× and
    8.4× smaller.
  - The reverse kernel needs no dP at all: only $P$ and an adjoint array of $n_{\text{entries}}\times s$, plus
    one $s\times s$ matrix.
  - Peak process RSS (numba): `TriJac` 324–688 MB, slots 271–343 MB, `Grad` 255–261 MB. About 245 MB of
    that is the Python/numba runtime.
- **Same timings from another session:** the Stepanov session measured Julia `kernel!` at (20,11) as
  20.5 ms and at (24,12) as 90 ms, consistent with the table.

## Why per-tree reverse mode wins at this size

- **Forward mode** carries $\partial\Phi/\partial x$ for every subtree: $s\times s(s-1)/2$ numbers per tree. An
  extension costs about $s^4/24$ multiply-adds, and the dP array does not fit in cache.
- **Per-tree reverse mode** computes row $t$ of $J$ by one adjoint sweep over the sub-DAG of $t$, which has
  at most about $2|t|$ entries. Each extension in the sweep costs about $s^2$, on vectors that stay in cache.
  - Total: about $N\cdot(\text{edges})\cdot s^2$, and no large arrays.
  - At (13,9) it ties with forward mode (0.157 vs 0.147 ms on the laptop). At orders 11–12 it is 4–5×
    faster than `rkjit` in numba, and 3.4–4.4× faster than the current kernel in Julia.

## Reduced sets of conditions in Stepanov-type designs

`count_conditions.py` evaluates the order residuals of the `structured2` parametrization $x(z)$ at 4
random $z$. A tree counts as identically satisfied if its residual is at rounding level ($\le 2\times10^{-14}$)
at all 4 points. The smallest maximum residual among the other trees is $\ge 0.046$, so the separation is
clear.

| design | s, p | params | identically satisfied | remaining | remaining by order 1..p |
|---|---|---|---|---|---|
| `stepanov15_p10` | 15, 10 | 44 | 156 of 1205 (13%) | 1049 | — |
| `lob17_p11_o12333_q4_seq3451122345_u012` | 17, 11 | 63 | 228 of 3047 (7.5%) | 2819 | 0,0,0,0,1,10,31,90,248,669,1770 |

- **Few conditions vanish.** In this parametrization D(1) is a residual, not built in, and the weights on
  node clusters are free. So only a small fraction of conditions hold by construction. Skipping them would
  save at most about 10% of the residual and Jacobian cost. It is not worth a special code path.
- **The remaining rows have full rank in $z$:** rank 44 and 63, equal to the number of parameters. The
  conditions are far from independent (rank $\ll$ number of rows). Exploiting that would need a
  reformulation into Stepanov's Q-type and D-type conditions, not dropping rows.
- **All seven q = 5 designs in `search/designs_hi.py` fail to build.** `structured2.System` raises "no point
  satisfying the structural constraints was found" for every one of them: `lob17/rad17`, `lob21` (2 kinds),
  `rad21`, `lob24` at $p=11$, and `lob21`/`lob24` at $p=12$. Either the stage-order-5 rows are infeasible with
  these openings, or the random consistent-point search needs more tries. I did not investigate which.

## Other ideas that were checked

- **Forming $J^TJ$ and $J^Tr$ without storing $J$.** $J$ itself is small: 19 MB at (24,12). The memory problem
  was dP, which the slot and reverse kernels remove. $J^Tr$ without $J$ is the adjoint `Grad`, 30–60× cheaper
  than forming $J$. $J^TJ$ from a stored $J$ costs 3–19 ms with BLAS, comparable to the reverse kernel, so
  streaming it would not save anything.
- **QR in x-space is now the largest single cost** (17–99 ms), larger than the Jacobian. LM variants that
  factor $J$ by QR (MINPACK, or a dense QR) should be replaced by the normal equations (Cholesky of
  $J^TJ+\lambda D$) in x-space, or the problem should be reduced to $z$ first. For structured searches with
  $n_z\approx80$–100, $J_z=J_xD$ costs 2–10 ms (measured by the Stepanov session), and $J_z^TJ_z$ is cheap.
- **Propagating derivatives directly in $z$.** Rows of $dA/dz$ are dense in all earlier $z$, so an
  extension costs about $s^2n_z$, which is more than the triangular x-space cost. Not pursued.
- **Sketched or random-combination rows** ($SJ$ by $n'$ adjoint sweeps): $n'\approx2n_z$ sweeps cost more
  than one reverse-kernel Jacobian. Not pursued.
- **A separate accumulation buffer, or `fastmath`, in the numba forward kernel** gave no gain at (13,9):
  0.152–0.155 ms vs 0.149 ms.

## Julia reverse kernel: why it was slower than numba, and the fix (2026-12-03, later)

The first Julia port (`kernel_rev!`) took 1.3–1.55× as long as numba's `TriJacRev`. Diagnosis with
`prof_rev.jl` and `llvm_check.jl`:
- **Not allocations:** `kernel_rev!` allocates 2.8–4.8 KB per call (the `A` matrix), and the new kernel
  32 bytes.
- **Not type instability:** `@code_warntype` shows no `::Any`.
- **Not bounds checks:** `-O3 --check-bounds=no` gives the same timings.
- **Not missing vectorization:** the LLVM IR of the inner loops uses `<8 x double>` (AVX-512).
- **Cause: memory layout.**
  - Julia arrays are column-major, so the inner loops over $j<i$ read `A[i, j]` with stride $s$.
  - Each tree wrote row $t$ of the $N\times n$ matrix `J` with stride $N$ (up to 7813 doubles).
  - In numba's row-major arrays both are contiguous.
- **Part of the apparent gap came from the comparison itself.** The two kernels had been timed in separate
  4-job batches, whose concurrent jobs differed. The table below compares them under equal conditions.

**Fix (`RevKernel2`, `kernel_rev2!` in `trijac_slots.jl`).**
- It keeps $A^T$, so the inner loops read contiguous memory.
- It writes the Jacobian transposed, `JT[q, t]` ($n\times N$), so each tree fills one contiguous column.
- It clears only the strict lower part of the per-tree $s\times s$ accumulator.
- It agrees with `kernel!` to $\le1.3\times10^{-15}$, and the profiler asserts $<10^{-14}$.
- A variant without `@simd` and with `muladd` in the short inner loops (`kernel_rev3!`) was 5–8% slower,
  and is kept only as a record.

**Clean comparison.** Each kernel ran alone on one physical core (CPU 4, sibling idle), one after another,
in 3 repeats (`results/results5.txt`, `results/results6.txt`). Times in ms, as ranges over the repeats:

| (s,p) | Julia `kernel_rev!` (before) | Julia `kernel_rev2!` (after) | numba `TriJacRev` | ratio after |
|---|---|---|---|---|
| (18,11) | 3.9–4.3 | 3.2–3.5 | 2.8–3.3 | 1.0–1.2 |
| (21,11) | 4.8–5.3 | 4.0–4.9 | 3.5–3.9 | 1.1–1.4 |
| (20,12) | 14.1–15.7 | 11.6–13.1 | 9.6–10.4 | 1.2–1.4 |
| (24,12) | 18.0–19.0 | 15.7–16.9 | 13.3–14.8 | 1.1–1.25 |

The ratios pair runs from the same repeat. The gap went from 1.24–1.64× to 1.0–1.4×, with a median of about 1.2×. I did not find the source of the rest.

**Don't convert back to `J`.**
- `kernel_rev2_J!` copies `JT'` into `K.J` with `transpose!` (the same output as `kernel!`). That copy costs
  0.6–1 ms at order 11 and 5–12 ms at order 12, which cancels the gain.
- Use `JT` directly: `mul!(Jo, transpose(RK.JT), Dzx)`. It costs the same as `mul!(Jo, K.J, Dzx)`, measured
  with `mul_check.jl`: 2.49 vs 2.36 ms at $N=3047$, $n=210$, $n_z=84$, and 11.2 vs 10.7 ms at $N=7813$,
  $n=300$, $n_z=96$.
- At order 12 this product costs about as much as the kernel itself.

## Recommendation

1. **Jacobian:** use per-tree reverse mode: `rkjit2.TriJacRev` in Python, and in Julia `kernel_rev2!`
   (`trijac_slots.jl`) with `transpose(RK.JT)` in place of `K.J`. It is 3.4–5× faster at orders 11–12, needs no dP buffer, and keeps its
   speed under parallel load. It returns the same $(r, J)$ as `TriJac` and `kernel!`, so it is a drop-in
   replacement.
2. **Gradient-only work** (line searches, continuation, screening by cost): use `rkjit2.Grad`. It costs
   2–4 residual evaluations.
3. **LM linear algebra:** at order 12 a dense QR of the x-space $J$ costs more than the Jacobian. Use the
   normal equations, or reduce to $z$ before factoring.
4. **Don't use JAX** at these sizes: it is 10× slower for residuals, 20× slower for Jacobians, and takes
   minutes to compile.
5. **Reduced condition sets** in the current structured parametrization save under 15% and are not worth it.

## Files

- `rkjit2.py`: `TriJacSlots`, `TriJacRev`, `Grad`. Self-test: `python3 rkjit2.py`, at (7,6)…(16,10)
  against `rkjit`.
- `selftest_large.py s p`: checks slots and `Grad` against `rkjit` at (18,11), (21,11), (20,12), (24,12).
  All passed, with relative errors $\le1.7\times10^{-15}$.
- `trijac_slots.jl`: Julia `SlotKernel`/`kernel_slots!`, `RevKernel`/`kernel_rev!`, and
  `RevKernel2`/`kernel_rev2!` (fastest; it writes `JT`), plus `kernel_rev2_J!` and the experimental
  `kernel_rev3!`, all for a `structured_ns` `Kernel`. `prof_rev.jl` profiles and checks them,
  `llvm_check.jl` inspects vectorization, and `mul_check.jl` times `transpose(JT)*D`. `bench_jl.jl` asserts agreement with `kernel!` before timing.
- `bench_py.py`, `bench_jl.jl`, `rev_try.py`, `vec_try.py`: benchmarks. `export_tables.py` writes the
  instruction tables.
- `count_conditions.py`: counts the identically satisfied conditions of a design.
- The raw results are in `results/`, copied from the workstation (`~/rk_eval_scaling/analysis/eval_scaling/`):
  `results.jsonl`, `results2.txt`, `results3.jsonl`, `results4.txt` (Julia profiles, 4 jobs at a time),
  and `results5.txt` and `results6.txt` (the clean one-core comparison).
