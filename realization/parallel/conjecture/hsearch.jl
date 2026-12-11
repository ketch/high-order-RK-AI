# Stage-deletion continuation: start from the GBS extrapolation tableau of order 2r (sequences GBS_NS, all chains,
# no extras) laid out on a schedule with widths `target` plus one extra slot at each of `nextra` levels; choose one
# stage D at each over-full level; then LM on [r(z); mu * o(z)] with o = the outgoing coefficients of D (b_D and the
# column entries a_(i,D)), for an increasing sequence of mu; finally delete D and run LM on the target schedule.
# r = caterpillar residuals of linear order p (lincond.jl).
# Usage: julia -t1 --project=ENV hsearch.jl p target_widths k0 k1 outdir [seed]   (env GBS_NS, SIG_PERT)
using LinearAlgebra; BLAS.set_num_threads(1)
using NonlinearSolve, Random, Printf
include(joinpath(@__DIR__, "lincond.jl")); include(joinpath(@__DIR__, "gbs.jl"))
p = parse(Int, ARGS[1]); target = parse.(Int, split(ARGS[2], ",")); k0, k1 = parse.(Int, ARGS[3:4]); outdir = ARGS[5]
seed = length(ARGS) >= 6 ? parse(Int, ARGS[6]) : 1
mkpath(outdir)
const GNS = parse.(Int, split(get(ENV, "GBS_NS", "2,4,6,8,10,12"), ","))
const SIGP = parse(Float64, get(ENV, "SIG_PERT", "0.0"))
nslots = sum(n - 1 for n in GNS); nextra = nslots - sum(target)
@assert nextra >= 0
st, stepT, freeT = schedule_free(target); LT = LinCond(p, st, freeT); ntT = ncond(LT)
tag = "p$(p)lin_w$(join(target, ""))_hom$(join(GNS, "-"))_q$(SIGP)_seed$(seed)"
logf = open(joinpath(outdir, "log_$(tag)_k$(k0)-$(k1).txt"), "w")
println(logf, "# deletion continuation: p=$p target widths $target, GBS $GNS ($nslots slots, $nextra to delete), SIG_PERT=$SIGP seed=$seed")
flush(logf)
alg = LevenbergMarquardt()

function lm(f!, j!, z0, nres, iters)
    prob = NonlinearLeastSquaresProblem(NonlinearFunction(f!; jac = j!, resid_prototype = zeros(nres)), z0)
    try
        solve(prob, alg; maxiters = iters, abstol = 1e-15, reltol = 1e-15).u
    catch e
        e isa LinearAlgebra.SingularException || e isa DomainError || rethrow()
        nothing
    end
end

function run(k)
    rng = MersenneTwister(hash((seed, k, "hom")))
    t0 = time()
    over = sort(randperm(rng, length(target))[1:nextra])
    widths = copy(target); widths[over] .+= 1
    res = gbs_start(GNS, widths, rng; sig_extra = 0.0, jitter = 0.9)
    res === nothing && (println(logf, "$k layout failed"); return)
    A, b, step = res; s = length(b)
    _, _, free = schedule_free(widths); L = LinCond(p, s, free); nz = nunk(L); nt = ncond(L)
    # D: one random stage at each over-full step
    D = [rand(rng, findall(==(lv), step)) for lv in over]
    od = Int[]
    for (e, (i, j)) in enumerate(free)
        j in D && push!(od, e)
    end
    append!(od, length(free) .+ D)
    z = vcat([A[i, j] for (i, j) in free], b) .+ SIGP .* randn(rng, nz)
    rb = zeros(nt); Jb = zeros(nt, nz)
    hist = String[]
    for mu in (1e-4, 1e-3, 1e-2, 1e-1, 1.0, 10.0, 100.0)
        f!(r, z, _) = (residual!(view(r, 1:nt), L, z); r[nt+1:end] .= mu .* z[od]; r)
        function j!(J, z, _)
            resjac!(rb, Jb, L, z); J[1:nt, :] .= Jb; J[nt+1:end, :] .= 0
            for (q, e) in enumerate(od)
                J[nt+q, e] = mu
            end
            J
        end
        zn = lm(f!, j!, z, nt + length(od), 400)
        zn === nothing && (push!(hist, "mu=$mu exception"); break)
        z = zn
        push!(hist, @sprintf("mu=%.0e r=%.1e o=%.1e", mu, maximum(abs, residual!(zeros(nt), L, z)), maximum(abs, z[od])))
    end
    # delete D: map the remaining stages to the target schedule (stages sorted by step, same order)
    Az, bz = unpack(L, z); keep = setdiff(1:s, D)
    @assert [step[i] for i in keep] == stepT
    zT = vcat([Az[keep[i], keep[j]] for (i, j) in freeT], bz[keep])
    rT0 = maximum(abs, residual!(zeros(ntT), LT, zT))
    fT!(r, z, _) = residual!(r, LT, z)
    jT!(J, z, _) = (resjac!(zeros(ntT), J, LT, z); J)
    zf = lm(fT!, jT!, zT, ntT, 3000)
    if zf === nothing
        println(logf, "$k 0 NaN NaN $(round(time() - t0, digits = 1)) D=$D over=$over after-delete $(@sprintf("%.1e", rT0)) | " * join(hist, "; ")); flush(logf); return
    end
    ro = maximum(abs, residual!(zeros(ntT), LT, zf)); mc = maximum(abs, zf)
    succ = Int(ro < 1e-10 && mc < 1e4)
    println(logf, "$k $succ $(@sprintf("%.2e", ro)) $(@sprintf("%.3g", mc)) $(round(time() - t0, digits = 1)) D=$D over=$over after-delete $(@sprintf("%.1e", rT0)) | " * join(hist, "; "))
    flush(logf)
    fn = succ == 1 ? "sol" : (ro < 1e-6 ? "near" : "")
    if fn != ""
        open(joinpath(outdir, "$(fn)_$(tag)_k$(k).txt"), "w") do io
            foreach(v -> println(io, repr(v)), z_to_x(LT, zf))
        end
    end
end
for k in k0:k1-1
    run(k)
end
println(logf, "# done"); close(logf)
