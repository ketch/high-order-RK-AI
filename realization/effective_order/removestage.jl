# Remove a stage from a D(1) method of effective order p by continuation (homotopy) along the solution set.
#
# Within the D(1) ansatz (eosearch2.jl "d1"), b' (A + C - I) = 0 with c_s = 1: if column i of A vanishes, then
# b_i (c_i - 1) = 0, so b_i = 0 (c_i != 1) and stage i is unused: deleting it gives an (s-1)-stage method.
# Here the extra residuals w * (A[j,i] - (1 - tau) A0[j,i]), j > i, are added and tau goes from 0 to 1.
# Usage: julia removestage.jl trees.json methodfile i nsteps outprefix [w=1]
# Output: outprefix.log, and outprefix.sol with the reduced method in the eosearch.jl layout (s-1 stages) if the
# final residual is below 1e-10 (to be refined with refine.jl).
include(joinpath(@__DIR__, "eosearch2.jl"))

function readm64(fn)
    a = Dict{Tuple{Int,Int},Float64}(); b = Dict{Int,Float64}()
    for ln in eachline(fn)
        w = split(ln); isempty(w) && continue
        w[1] == "a" && (a[(parse(Int, w[2]), parse(Int, w[3]))] = parse(Float64, w[4]))
        w[1] == "b" && (b[parse(Int, w[2])] = parse(Float64, w[3]))
    end
    s = length(b); z = Float64[]
    for i in 2:s, j in 1:i-1
        i == s && j == 1 && continue
        push!(z, a[(i, j)])
    end
    s, z
end

function main_rs()
    fn = ARGS[1]; mf = ARGS[2]; irm = parse(Int, ARGS[3]); nsteps = parse(Int, ARGS[4]); pre = ARGS[5]
    w = length(ARGS) >= 6 ? parse(Float64, ARGS[6]) : 1.0
    D1MODE[] = true
    s, z0 = readm64(mf)
    D, _ = load_trees(fn, s); P = build_proj(D)
    nr = sum(size(P.NT[n], 1) for n in 2:D.p)
    A0, _ = tableau_of(z0, s)
    rows = collect(irm+1:s)
    ne = nr + length(rows)
    tau = Ref(0.0)
    function F!(r, z)
        vp_resid!(view(r, 1:nr), z, D, P, s)
        A, _ = tableau_of(z, s)
        for (k, j) in enumerate(rows)
            r[nr+k] = w * (A[j, irm] - (1 - tau[]) * A0[j, irm])
        end
        r
    end
    log = open(pre * ".log", "w")
    println(log, "# removestage p=$(D.p) s=$s remove stage $irm, $(length(rows)) column entries, nsteps=$nsteps")
    z = copy(z0)
    rr = zeros(ne)
    for k in 1:nsteps
        tau[] = k / nsteps
        cfg = ForwardDiff.JacobianConfig(F!, rr, z)
        prob = NonlinearLeastSquaresProblem(NonlinearFunction((r, x, _) -> F!(r, x);
                    jac = (Jm, x, _) -> ForwardDiff.jacobian!(Jm, F!, rr, x, cfg), resid_prototype = zeros(ne)), z)
        sol = solve(prob, LevenbergMarquardt(); maxiters = 2000, abstol = 1e-15, reltol = 1e-15)
        z = sol.u
        r = zeros(ne); F!(r, z)
        @printf(log, "tau %.4f res %.3e maxA %.3e steps %d\n", tau[], maximum(abs, r), maximum(abs, z), sol.stats.nsteps)
        flush(log)
    end
    r = zeros(ne); F!(r, z)
    A, b = tableau_of(z, s)
    println(log, "# final residual $(maximum(abs, r)); b[$irm] = $(b[irm]); c[$irm] = $(sum(A[irm, :]))")
    if maximum(abs, r) < 1e-10
        keep = [j for j in 1:s if j != irm]
        A2 = A[keep, keep]; b2 = b[keep]; s2 = s - 1
        D2, nx2 = load_trees(fn, s2); P2 = build_proj(D2)
        # beta via variable projection on the reduced method (full parametrization)
        D1MODE[] = false
        z2 = Float64[]
        for i in 2:s2, j in 1:i-1
            push!(z2, A2[i, j])
        end
        append!(z2, b2[2:end])
        be = zeros(D2.nt); r2 = zeros(sum(size(P2.NT[n], 1) for n in 2:D2.p))
        vp_resid!(r2, z2, D2, P2, s2; betaout = be)
        x = zeros(nx2); q = 0
        for i in 2:s2, j in 1:i-1
            q += 1; x[q] = A2[i, j]
        end
        x[q+1:q+s2] .= b2
        for t in 1:D2.nt
            D2.bidx[t] > 0 && (x[D2.bidx[t]] = be[t])
        end
        rf = zeros(D2.nt); resid!(rf, x, D2, s2, true)
        println(log, "# reduced method: s=$s2 full residual $(maximum(abs, rf))")
        open(pre * ".sol", "w") do io
            println(io, "# removestage from $(basename(mf)) stage $irm res $(maximum(abs, rf)) p $(D2.p) s $s2")
            println(io, join([repr(v) for v in x], " "))
        end
    end
    close(log)
end

main_rs()
