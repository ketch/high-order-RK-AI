# Random-start LM search for s-stage explicit methods of effective order 7 with c_pi = c_pj prescribed
# (check B of seff7_repeated; own driver, not eo7r.jl). Constraint as a residual row (rep.jl), node-gap hinge
# rows on all other pairs, size hinge rows; NonlinearSolve LevenbergMarquardt() (nlsolve_lm.jl, from
# ../seff7_search_b/). Real starts: nodes uniform on [-0.25, 1.25] with c_pj reset to c_pi, other a_ij ~ N(0, 0.5^2),
# full mode b_i ~ 1/s + N(0, 0.3^2) (EFFB_BSTART=unit), beta ~ N(0, 0.05^2).
# usage: julia rsearch.jl NAME s mode(full|d1) pi pj delta R seed tmax
# Writes NAME.log (one line per start) and NAME.sol (candidates: res < 1e-10 and |c_pi - c_pj| < 1e-10;
# full form A strict lower, b, beta).
include(joinpath(@__DIR__, "rep.jl")); include(joinpath(@__DIR__, "nlsolve_lm.jl"))

name = ARGS[1]
s = parse(Int, ARGS[2]); mode = Symbol(ARGS[3])
pi_ = parse(Int, ARGS[4]); pj = parse(Int, ARGS[5])
delta = parse(Float64, ARGS[6]); R = parse(Float64, ARGS[7])
seed = parse(Int, ARGS[8]); tmax = parse(Float64, ARGS[9])
maxit = parse(Int, get(ENV, "EFFB_MAXIT", "2000"))
ENV["EFFB_BSTART"] = get(ENV, "EFFB_BSTART", "unit")

tb = EffB.build_tables(7)
cfg = EffB.Cfg(s, 7, mode, false, delta, R, NaN)
fj, nx = make_fast_rep(cfg, tb, pi_, pj)
rng = MersenneTwister(seed)
logf = open(name * ".log", "w"); solf = open(name * ".sol", "w")
println(logf, "# rsearch.jl $(join(ARGS, ' ')) maxit=$maxit bstart=$(ENV["EFFB_BSTART"]) nunk=$nx")
println(logf, "# start res con gapo i j maxAb iters secs F | c_1 ... c_s")
t0 = time()
k = 0
while time() - t0 < tmax
    global k += 1
    x0 = make_start_rep(rng, cfg, tb, pi_, pj)
    t1 = time()
    x, F, it = try
        lm_ns(fj, x0; maxit=maxit)
    catch err
        @printf(logf, "# start %d error %s\n", k, string(err)); flush(logf); continue
    end
    A, b, beta = EffB.unpack(x, cfg, tb)
    d = diag_rep(A, b, beta, tb, pi_, pj)
    @printf(logf, "%d %.3e %.3e %.3e %d %d %.3e %d %.2f %.3e | %s\n", k, d.res, d.con, d.gapo, d.pr[1], d.pr[2], d.mx,
        it, time() - t1, F, join([@sprintf("%.6f", v) for v in d.c], " "))
    flush(logf)
    if d.res < 1e-10 && d.con < 1e-10
        @printf(solf, "# start %d res %.3e con %.3e gapo %.3e pair %d %d maxAb %.3e sd %.3e\n", k, d.res, d.con, d.gapo,
            d.pr[1], d.pr[2], d.mx, d.sd)
        println(solf, join([repr(v) for v in EffB.full_from(A, b, beta, tb)], " "))
        flush(solf)
    end
end
println(logf, "# done: $(k) starts in $(round(time() - t0, digits=1)) s")
close(logf); close(solf)
