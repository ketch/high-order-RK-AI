# Variable-projection search (as ../eosearch2.jl) in the "Newton chart" of explicit methods:
#   unknowns z = [c_2..c_s, Ahat (strictly lower, columns 2..s-1 of the Newton basis, row by row), bhat_2..bhat_s].
# The algebra of stage vectors is C[t]/(f), f = prod (t - c_i), written in the Newton basis N_k = prod_{l<=k} (t - c_l)
# (k = 0..s-1, c_1 = 0); multiplication by t is the lower bidiagonal matrix with diagonal c and subdiagonal 1.
# A acts as the strictly lower triangular matrix Ahat with first column e_2 (A1 = c = t = N_1); b acts as the row
# bhat with bhat_1 = 1 (sum b = 1). alpha(t) = bhat' Phihat(t), Phihat(.) = e_1, Phihat([t_1..t_m]) = product of
# Ahat Phihat(t_i) in the algebra. For distinct nodes this is the method A = G Ahat G^-1, b' = bhat' G^-1 with
# G_ik = N_k(c_i); for coinciding nodes it is a confluent limit (stage derivatives), with finite coordinates.
# Usage: julia nvp.jl trees.json s nstarts seed outprefix [initscale] [maxiters] [fixed c_2]
# Log: one line per start with the VP residual, max |z|, and the smallest node gap min_{i<j} |c_i - c_j|.
include(joinpath(@__DIR__, "nvp_lib.jl"))

function main_n()
    fn = ARGS[1]; s = parse(Int, ARGS[2]); nstarts = parse(Int, ARGS[3]); seed = parse(Int, ARGS[4])
    pre = ARGS[5]
    isc = length(ARGS) >= 6 ? parse(Float64, ARGS[6]) : 1.0
    maxit = length(ARGS) >= 7 ? parse(Int, ARGS[7]) : 3000
    length(ARGS) >= 8 && (FIXC2[] = parse(Float64, ARGS[8]))
    D, nxfull = load_trees(fn, s)
    P = build_proj(D)
    nz = (s - 1) + sum(i - 2 for i in 3:s) + (s - 1)      # c_2..c_s, Ahat (i >= 3, 2 <= j < i), bhat_2..bhat_s
    nr0 = sum(size(P.NT[n], 1) for n in 2:D.p)
    g!(r, y) = vp_resid!(r, y, D, P, s)
    rr = zeros(nr0)
    cfg = ForwardDiff.JacobianConfig(g!, rr, zeros(nz))
    f!(r, z, _) = g!(r, z)
    j!(Jm, z, _) = ForwardDiff.jacobian!(Jm, g!, rr, z, cfg)
    log = open(pre * ".log", "a"); solf = open(pre * ".sol", "a")
    println(log, "# Newton chart VP p=$(D.p) s=$s nz=$nz nres=$nr0 seed=$seed initscale=$isc maxit=$maxit")
    flush(log)
    rng = MersenneTwister(seed)
    for k in 1:nstarts
        z0 = isc .* randn(rng, nz)
        t0 = time()
        prob = NonlinearLeastSquaresProblem(NonlinearFunction(f!; jac = j!, resid_prototype = zeros(nr0)), z0)
        sol = try
            solve(prob, LevenbergMarquardt(); maxiters = maxit, abstol = 1e-15, reltol = 1e-15)
        catch err
            println(log, "start $k error $(typeof(err))"); flush(log); continue
        end
        z = sol.u
        okf = all(isfinite, z)
        r = zeros(nr0); okf && g!(r, z)
        mx = okf ? maximum(abs, r) : Inf
        c = vcat(0.0, z[1:s-1]); isnan(FIXC2[]) || (c[2] = FIXC2[])
        gap = minimum(abs(c[i] - c[j]) for i in 1:s for j in i+1:s)
        ok = okf && mx < 1e-10
        @printf(log, "start %d ok %d res %.3e maxz %.3e gap %.3e steps %d time %.2f %s c %s\n", k, ok, mx,
                maximum(abs, z), gap, sol.stats.nsteps, time() - t0, string(sol.retcode),
                join([@sprintf("%.4f", v) for v in c], ","))
        flush(log)
        if ok
            println(solf, "# Newton chart seed $seed start $k res $mx p $(D.p) s $s gap $gap")
            println(solf, join([repr(v) for v in z], " "))
            flush(solf)
        end
    end
    close(log); close(solf)
end

main_n()
