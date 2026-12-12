# cont87.jl: continuation from an (s+1)-stage method of effective order p toward an s-stage one by driving
# stage k out: b_k = t b_k^0 and a_ik = t a_ik^0 (i > k) are fixed, t goes from 1 to 0, all other A, b, beta entries
# follow (LM at each step, warm start with secant predictor, step halving). At t = 0 stage k is unused.
# Usage: julia cont87.jl tables.json z.txt k out [delta] [R]
#   z.txt: eobj parameter vector of the method (make_starts.py ... z), full mode.
include(joinpath(@__DIR__, "eo7.jl"))

function main_cont()
    Tb = load(ARGS[1]); s = Tb.s
    z0 = [parse(Float64, l) for l in readlines(ARGS[2]) if !isempty(strip(l))]
    k = parse(Int, ARGS[3]); out = ARGS[4]
    delta = length(ARGS) >= 5 ? parse(Float64, ARGS[5]) : 0.0
    R = length(ARGS) >= 6 ? parse(Float64, ARGS[6]) : 0.0
    cfg = Cfg(mode = :full, delta = delta, R = R)
    nA = s * (s - 1) ÷ 2
    # positions in the full vector (A strict lower row by row, b, beta) of the entries driven to zero
    pos = Int[]; kk = 0
    for i in 2:s, j in 1:i-1
        kk += 1; (j == k) && push!(pos, kk)
    end
    push!(pos, nA + k)
    free = setdiff(1:length(z0), pos)
    v0 = z0[pos]
    nE = length(Tb.tm); nr = nE + npen(s, cfg)
    tcur = Ref(1.0)
    function assemble(zf::AbstractVector{T}) where {T}
        z = zeros(T, length(z0)); z[free] .= zf; z[pos] .= tcur[] .* v0; z
    end
    g!(r, zf) = resid!(r, assemble(zf), Tb, cfg)
    rr = zeros(nr)
    f!(r, zf, _) = g!(r, zf)
    j!(Jm, zf, _) = ForwardDiff.jacobian!(Jm, g!, rr, zf)
    io = open(out, "w")
    println(io, "# cont87 tables=$(ARGS[1]) z=$(ARGS[2]) k=$k delta=$delta R=$R; columns: t res gap maxAb c2 steps")
    zf = z0[free]; zprev = copy(zf); t = 1.0; tprev = 1.0; h = 0.02
    function solveat(tt, zs)
        tcur[] = tt
        prob = NonlinearLeastSquaresProblem(NonlinearFunction(f!; jac = j!, resid_prototype = zeros(nr)), zs)
        sol = solve(prob, LevenbergMarquardt(); maxiters = 300, abstol = 1e-15, reltol = 1e-15)
        r = zeros(nr); g!(r, sol.u)
        sol.u, maximum(abs, r[1:nE]), (nr > nE ? maximum(abs, r[nE+1:end]) : 0.0), sol.stats.nsteps
    end
    while t > 0 && h > 1e-6
        tn = max(t - h, 0.0)
        zp = t == tprev ? zf : zf .+ (zf .- zprev) .* ((tn - t) / (t - tprev))
        zn, res, pen, nst = solveat(tn, zp)
        if res < 1e-11 && pen == 0
            A, b, _ = tableau(assemble(zn), s, cfg)
            c = vec(sum(A, dims = 2)); gap = minimum(abs(c[i] - c[j]) for i in 2:s for j in 1:i-1)
            @printf(io, "%.6e %.2e %.3e %.3e %.4e %d\n", tn, res, gap, max(maximum(abs, A), maximum(abs, b)), c[2], nst)
            flush(io)
            zprev = zf; tprev = t; zf = zn; t = tn; h = min(2h, 0.05)
        else
            h /= 2
        end
    end
    A, b, _ = tableau(assemble(zf), s, cfg)
    @printf(io, "# end t = %.6e (h = %.1e)\n", t, h)
    println(io, "# final A b beta: ", join([repr(x) for x in assemble(zf)], " "))
    close(io)
end
main_cont()
