# Complex variable-projection search: the residual of ../eosearch2.jl (beta eliminated) evaluated at complex
# tableaux z = x + i y; Levenberg-Marquardt on the real 2n-dimensional problem [Re r; Im r] (r is holomorphic).
# Usage: julia cvp.jl trees.json s nstarts seed outprefix [initscale] [maxiters] [full|d1]
# A start is reported "ok" if max |r| < 1e-10 (complex residual of all T_p conditions, VP form).
include(joinpath(@__DIR__, "cvp_lib.jl"))

function main_c()
    fn = ARGS[1]; s = parse(Int, ARGS[2]); nstarts = parse(Int, ARGS[3]); seed = parse(Int, ARGS[4])
    pre = ARGS[5]
    isc = length(ARGS) >= 6 ? parse(Float64, ARGS[6]) : 1.0
    maxit = length(ARGS) >= 7 ? parse(Int, ARGS[7]) : 3000
    mode = length(ARGS) >= 8 ? ARGS[8] : "full"
    D1MODE[] = mode == "d1"
    D, nxfull = load_trees(fn, s)
    P = build_proj(D)
    nz = D1MODE[] ? s * (s - 1) ÷ 2 - 1 : s * (s - 1) ÷ 2 + s - 1
    nr0 = sum(size(P.NT[n], 1) for n in 2:D.p)
    function g!(r, y)
        T = eltype(y)
        z = Complex{T}.(y[1:nz], y[nz+1:2nz])
        rc = zeros(Complex{T}, nr0)
        vp_resid!(rc, z, D, P, s)
        r[1:nr0] .= real.(rc); r[nr0+1:2nr0] .= imag.(rc)
        r
    end
    rr = zeros(2nr0)
    cfg = ForwardDiff.JacobianConfig(g!, rr, zeros(2nz))
    f!(r, z, _) = g!(r, z)
    j!(Jm, z, _) = ForwardDiff.jacobian!(Jm, g!, rr, z, cfg)
    alg = LevenbergMarquardt()
    log = open(pre * ".log", "a"); solf = open(pre * ".sol", "a")
    println(log, "# complex VP p=$(D.p) s=$s ntrees=$(D.nt) nz=$nz nres=$nr0 seed=$seed initscale=$isc maxit=$maxit mode=$mode")
    flush(log)
    rng = MersenneTwister(seed)
    for k in 1:nstarts
        y0 = isc .* randn(rng, 2nz) ./ sqrt(2)
        t0 = time()
        prob = NonlinearLeastSquaresProblem(NonlinearFunction(f!; jac = j!, resid_prototype = zeros(2nr0)), y0)
        sol = try
            solve(prob, alg; maxiters = maxit, abstol = 1e-15, reltol = 1e-15)
        catch err
            println(log, "start $k error $(typeof(err))"); flush(log); continue
        end
        y = sol.u
        r = zeros(2nr0); okf = all(isfinite, y)
        okf && g!(r, y)
        mx = okf ? maximum(abs, r) : Inf
        ok = okf && mx < 1e-10
        @printf(log, "start %d ok %d res %.3e maxabs %.3e maxim %.3e steps %d time %.2f %s\n", k, ok, mx,
                maximum(abs, y), maximum(abs, y[nz+1:end]), sol.stats.nsteps, time() - t0, string(sol.retcode))
        flush(log)
        if ok
            println(solf, "# complex VP seed $seed start $k res $mx p $(D.p) s $s mode $mode (re parts then im parts of z)")
            println(solf, join([repr(v) for v in y], " "))
            flush(solf)
        end
    end
    close(log); close(solf)
end

main_c()
