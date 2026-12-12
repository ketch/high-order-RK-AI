# Random-start LM search for s-stage explicit methods of effective order 7 (check B, own code).
# usage: julia search.jl NAME s mode(full|d1) cplx(0|1) delta R kind(normal|unif) seed tmax_seconds [c2fix]
# Writes NAME.log (one line per start) and NAME.sol (candidates res < 1e-10, full form: A strict lower, b, beta;
# complex: real parts then imaginary parts).
include(joinpath(@__DIR__, "effb.jl")); include(joinpath(@__DIR__, "nlsolve_lm.jl"))
using .EffB, Random, Printf, LinearAlgebra

name = ARGS[1]
s = parse(Int, ARGS[2]); mode = Symbol(ARGS[3]); cplx = ARGS[4] == "1"
delta = parse(Float64, ARGS[5]); R = parse(Float64, ARGS[6]); kind = Symbol(ARGS[7])
seed = parse(Int, ARGS[8]); tmax = parse(Float64, ARGS[9])
c2fix = length(ARGS) >= 10 ? parse(Float64, ARGS[10]) : NaN
isc = parse(Float64, get(ENV, "EFFB_ISC", "0.5"))
maxit = parse(Int, get(ENV, "EFFB_MAXIT", "2000"))
solver = get(ENV, "EFFB_SOLVER", "ns")   # ns = NonlinearSolve LevenbergMarquardt(); own = EffB.lm

tb = EffB.build_tables(7)
cfg = EffB.Cfg(s, 7, mode, cplx, delta, R, c2fix)
fj, nx = EffB.make_fast(cfg, tb)
rng = MersenneTwister(seed)
logf = open(name * ".log", "w"); solf = open(name * ".sol", "w")
println(logf, "# search.jl $(join(ARGS, ' ')) isc=$isc maxit=$maxit solver=$solver bstart=$(get(ENV, "EFFB_BSTART", "normal")) nunk=$(nx)")
println(logf, "# start res gap i j maxAb iters secs F")
t0 = time()
k = 0
while time() - t0 < tmax
    global k += 1
    x0 = EffB.make_start(rng, cfg, tb, kind; isc=isc)
    t1 = time()
    x, F, it = try
        solver == "ns" ? lm_ns(fj, x0; maxit=maxit) : EffB.lm(fj, x0; maxit=maxit)
    catch err
        @printf(logf, "# start %d error %s\n", k, string(err)); flush(logf); continue
    end
    res, gap, pr, mx, A, b = EffB.diagnose(x, cfg, tb)
    @printf(logf, "%d %.3e %.3e %d %d %.3e %d %.2f %.3e\n", k, res, gap, pr[1], pr[2], mx, it, time() - t1, F)
    flush(logf)
    if res < 1e-10
        n = EffB.nunk_real(cfg, tb)
        z = cplx ? [complex(x[i], x[n + i]) for i in 1:n] : complex.(x)
        Az, bz, betaz = EffB.unpack(z, cfg, tb)
        full = EffB.full_from(Az, bz, betaz, tb)
        @printf(solf, "# start %d res %.3e gap %.3e pair %d %d maxAb %.3e\n", k, res, gap, pr[1], pr[2], mx)
        println(solf, join([repr(real(v)) for v in full], " ") * (cplx ? " " * join([repr(imag(v)) for v in full], " ") : ""))
        flush(solf)
    end
end
println(logf, "# done: $(k) starts in $(round(time() - t0, digits=1)) s")
close(logf); close(solf)
