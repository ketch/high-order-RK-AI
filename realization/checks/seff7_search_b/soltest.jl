# compare solvers on identical (8,7) d1 starts: own LM (Marquardt scaling), own LM (identity damping), NonlinearSolve LM
include(joinpath(@__DIR__, "effb.jl")); include(joinpath(@__DIR__, "nlsolve_lm.jl"))
using .EffB, Random, Printf
tb = EffB.build_tables(7)
cfg = EffB.Cfg(parse(Int, ARGS[1]), 7, Symbol(ARGS[2]), false, 1e-3, 100.0, NaN)
fj, n = EffB.make_fast(cfg, tb)
nst = parse(Int, ARGS[3]); solver = ARGS[4]
rng = MersenneTwister(77)
starts = [EffB.make_start(rng, cfg, tb, :unif) for k in 1:nst]
run1(x0) = solver == "ns" ? lm_ns(fj, x0) : EffB.lm(fj, x0; scaling=Symbol(solver))
run1(starts[1])
t = @elapsed rs = [begin x, F, it = run1(x0); EffB.diagnose(x, cfg, tb)[1] end for x0 in starts]
@printf("%s: %d starts, %.1f s, candidates %d, res < 1e-8: %d, median res %.1e\n", solver, nst, t, count(<(1e-10), rs), count(<(1e-8), rs), sort(rs)[div(nst, 2)])
