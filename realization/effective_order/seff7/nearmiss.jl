# Real VP search as ../eosearch2.jl, but saving the final tableau of every start with VP residual below thr
# (near-misses), to study how the coefficients diverge.
# Usage: julia nearmiss.jl trees.json s nstarts seed outprefix thr [initscale] [maxiters] [full|d1]
# Output: outprefix.nm, one block per saved start: header line, A rows, b, c.
include(joinpath(@__DIR__, "..", "eosearch2.jl"))

function main_nm()
    fn = ARGS[1]; s = parse(Int, ARGS[2]); nstarts = parse(Int, ARGS[3]); seed = parse(Int, ARGS[4])
    pre = ARGS[5]; thr = parse(Float64, ARGS[6])
    isc = length(ARGS) >= 7 ? parse(Float64, ARGS[7]) : 1.0
    maxit = length(ARGS) >= 8 ? parse(Int, ARGS[8]) : 3000
    mode = length(ARGS) >= 9 ? ARGS[9] : "full"
    D1MODE[] = mode == "d1"
    D, nxfull = load_trees(fn, s)
    P = build_proj(D)
    nz = D1MODE[] ? s * (s - 1) ÷ 2 - 1 : s * (s - 1) ÷ 2 + s - 1
    nr0 = sum(size(P.NT[n], 1) for n in 2:D.p)
    g!(r, y) = vp_resid!(r, y, D, P, s)
    rr = zeros(nr0)
    cfg = ForwardDiff.JacobianConfig(g!, rr, zeros(nz))
    f!(r, z, _) = g!(r, z)
    j!(Jm, z, _) = ForwardDiff.jacobian!(Jm, g!, rr, z, cfg)
    out = open(pre * ".nm", "a")
    rng = MersenneTwister(seed)
    for k in 1:nstarts
        z0 = isc .* randn(rng, nz)
        prob = NonlinearLeastSquaresProblem(NonlinearFunction(f!; jac = j!, resid_prototype = zeros(nr0)), z0)
        sol = try
            solve(prob, LevenbergMarquardt(); maxiters = maxit, abstol = 1e-15, reltol = 1e-15)
        catch
            continue
        end
        z = sol.u
        all(isfinite, z) || continue
        r = zeros(nr0); g!(r, z); mx = maximum(abs, r)
        mx < thr || continue
        A, b = tableau_of(z, s); c = vec(sum(A, dims = 2))
        @printf(out, "# start %d vpres %.3e maxAb %.3e\n", k, mx, maximum(abs, vcat(vec(A), b)))
        for i in 1:s
            println(out, "A ", join([@sprintf("%.10e", A[i, j]) for j in 1:s], " "))
        end
        println(out, "b ", join([@sprintf("%.10e", v) for v in b], " "))
        println(out, "c ", join([@sprintf("%.10e", v) for v in c], " "))
        flush(out)
    end
    close(out)
end

main_nm()
