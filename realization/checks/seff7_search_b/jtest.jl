# compare the fast (r, J) of make_fast with ForwardDiff of make_fun, all modes; then time both
include(joinpath(@__DIR__, "effb.jl"))
using .EffB, Random, Printf, LinearAlgebra
tb = EffB.build_tables(7)
rng = MersenneTwister(5)
for (s, mode, cplx, c2) in [(7, :d1, false, NaN), (7, :full, false, NaN), (8, :d1, true, NaN), (7, :full, true, NaN), (7, :d1, false, 0.1)]
    cfg = EffB.Cfg(s, 7, mode, cplx, 0.3, 1.5, c2)    # hinges active at random points
    f, n = EffB.make_fun(cfg, tb)
    fj, n2 = EffB.make_fast(cfg, tb)
    @assert n == n2
    x = EffB.make_start(rng, cfg, tb, :unif)
    r1, J1 = EffB.fj_from_f(f, n)(x)
    r2, J2 = fj(x)
    nh = count(!iszero, r1[end-(div(s*(s-1),2)+s+div(s*(s-1),2))+1:end])
    @printf("s=%d %s cplx=%d c2=%s: |r diff| %.1e  |J diff| %.1e  (|J| %.1e, active hinge rows %d)\n", s, mode, cplx, c2,
        maximum(abs, r1 - r2), maximum(abs, J1 - J2), maximum(abs, J1), nh)
    t1 = @elapsed for k in 1:50; EffB.fj_from_f(f, n)(x); end
    t2 = @elapsed for k in 1:50; fj(x); end
    @printf("   time per (r,J): ForwardDiff %.2f ms, fast %.2f ms\n", 1000t1 / 50, 1000t2 / 50)
end
