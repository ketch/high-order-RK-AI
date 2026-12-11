# Complex search with the joint residual of eobj.jl (A, b, beta complex; LM on real and imaginary parts).
# alpha(t) = sum_i b_i Phi_i(t) (bilinear, holomorphic). Usage: julia ceobj.jl tables.json nstarts seed outprefix [initscale] [maxiters]
include(joinpath(@__DIR__, "eobj.jl"))
function cmain()
    Tb = load(ARGS[1]); nstarts = parse(Int, ARGS[2]); seed = parse(Int, ARGS[3]); pre = ARGS[4]
    isc = length(ARGS) >= 5 ? parse(Float64, ARGS[5]) : 1.0
    maxit = length(ARGS) >= 6 ? parse(Int, ARGS[6]) : 3000
    s = Tb.s; nAb = s * (s - 1) ÷ 2 + s; nz = nAb + length(Tb.btrees); nr = length(Tb.tm)
    function g!(r, w)
        z = complex.(w[1:nz], w[nz+1:end])
        rc = zeros(eltype(z), nr)
        resid!(rc, z, Tb, nothing)
        r[1:nr] .= real.(rc); r[nr+1:end] .= imag.(rc)
        r
    end
    rr = zeros(2nr); cfg = ForwardDiff.JacobianConfig(g!, rr, zeros(2nz))
    f!(r, w, _) = g!(r, w)
    j!(Jm, w, _) = ForwardDiff.jacobian!(Jm, g!, rr, w, cfg)
    log = open(pre * ".log", "a"); solf = open(pre * ".sol", "a")
    println(log, "# ceobj complex joint LM s=$s p=$(Tb.p) tables=$(ARGS[1]) nz=$nz (complex) nres=$nr seed=$seed initscale=$isc maxit=$maxit"); flush(log)
    rng = MersenneTwister(seed)
    for k in 1:nstarts
        w0 = zeros(2nz); w0[1:nAb] .= isc .* randn(rng, nAb); w0[nz+1:nz+nAb] .= isc .* randn(rng, nAb)
        t0 = time()
        prob = NonlinearLeastSquaresProblem(NonlinearFunction(f!; jac = j!, resid_prototype = zeros(2nr)), w0)
        sol = try
            solve(prob, LevenbergMarquardt(); maxiters = maxit, abstol = 1e-15, reltol = 1e-15)
        catch err
            println(log, "start $k error $(typeof(err))"); flush(log); continue
        end
        w = sol.u; r = zeros(2nr)
        okf = all(isfinite, w); okf && g!(r, w)
        mx = okf && all(isfinite, r) ? maximum(abs, r) : Inf
        z = complex.(w[1:nz], w[nz+1:end])
        A, b, _ = unpack(z, Tb, nothing)
        c = vec(sum(A, dims = 2))
        gap = minimum(abs(c[i] - c[j]) for i in 2:s for j in 1:i-1)
        @printf(log, "start %d ok %d res %.3e c2 %.4e maxAb %.3e maxIm %.3e gap %.2e steps %d time %.2f %s\n",
                k, mx < 1e-10, mx, abs(c[2]), max(maximum(abs, A), maximum(abs, b)),
                max(maximum(abs ∘ imag, A), maximum(abs ∘ imag, b)), gap, sol.stats.nsteps, time() - t0, string(sol.retcode))
        flush(log)
        if mx < 1e-10
            println(solf, "# start $k res $mx (real parts then imaginary parts of z)"); println(solf, join(repr.(w), " ")); flush(solf)
        end
    end
    close(log); close(solf)
end
cmain()
