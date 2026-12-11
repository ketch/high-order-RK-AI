# Checker B of `realization/parallel/conjecture/NOTES.md`: working notes

Date: 2026-12-11. The results, labels and verdict are in `CHECK.md`; this file lists the code, the runs and how to
reproduce them. No methods were found or stored (the only solutions computed are numerical order-12 and order-10
points near GBS tableaux, which add nothing to the stage or processor bounds; the order-10 ones duplicate the
note's calibration). Not checked by anyone else.

## Code (my own; none of the note's code is included or called)

| file | what |
|---|---|
| `cat.jl` | caterpillar conditions by words; exact GBS tableau and its placement on a schedule; residuals (rel / abs) and Jacobian generic in the number type (Float64, MultiFloats, BigFloat, Rational, and `Zp` = integers modulo a prime); rank modulo a prime; exact defects; reader for method files |
| `test_cat.jl` | unit checks (exact order of GBS(2,4,6), GBS(2,4,6,8); Jacobian against BigFloat central differences; rank modulo p against float64 numerical rank) |
| `spec.jl` | Part 1: exact GBS, exact linear order, rank modulo two primes, 320-bit singular values in rel and abs scaling, and the float64 view |
| `evalcond.jl` | rounding amplification E_w at exact GBS points and at method files |
| `lm.jl` | Parts 2-3: LM (SVD of the column-scaled Jacobian, geodesic acceleration) in Float64 / Float64x2 / Float64x4; modes `ctl` (order-12 starts around GBS(2,...,12)), `cal` (order-10 calibration), `calpol` (Float64x2 polish of the calibration successes), `xlm` (extended-precision LM from a point file; `XLAYOUT=1` reads the note's x layout) |
| `xspec.jl` | singular values (Float64x2/x4) and E_w at points near the GBS(2,...,12) layout |
| `ws_logs/` | copies of the workstation logs and outputs (spectra, trajectories, pids) |

## Reproduce (workstation, Julia 1.10, environment with MultiFloats and GenericLinearAlgebra)

```
julia --project=ENV test_cat.jl                                   # 1 min
julia --project=ENV spec.jl gbs12 320 out/gbs12                   # 27 min (two 320-bit SVDs of 2048 x 661)
julia --project=ENV spec.jl gbs10 320 out/gbs10                   # 2 min
K28FILE=<note's k28 method file> julia --project=ENV spec.jl k28 320 out/k28
julia --project=ENV lm.jl cal 0 30 3000 out/cal                   # 45 min
julia --project=ENV lm.jl calpol 0 30 out/cal                     # 12 min
julia --project=ENV lm.jl ctl SIG 0 1 MAXIT OUTDIR                # float64 control from GBS(2..12) + SIG N(0,1)
MU0=.. MUDEC=.. julia --project=ENV lm.jl xlm ctl 2 FILE MAXIT OUT [MAXSEC]   # Float64x2 LM from FILE
julia --project=ENV xspec.jl 4 FILE...                            # spectra at points
P=10 julia evalcond.jl METHODFILE
```

Workstation folder `~/rk_chk_pconj_b`, cores 28 and 29, 16 GB caps (`run.sh`: systemd-run scope, taskset,
detached); PIDs in `pids.txt`.
