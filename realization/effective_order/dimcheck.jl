# Local dimension of the solution set at refined methods: singular values of the Jacobian of the
# variable-projection residual (eosearch2.jl, unknowns A and b_2..b_s; BigFloat 256 bits).
# Usage: julia dimcheck.jl trees.json [d1] method files...   (prints nz, rank at gap, and the singular values
# around the gap); local dimension = nz - rank if the point is a smooth point of the solution set [N].
include(joinpath(@__DIR__, "eosearch2.jl"))


function readm(fn)
    a = Dict{Tuple{Int,Int},BigFloat}(); b = Dict{Int,BigFloat}()
    for ln in eachline(fn)
        w = split(ln); isempty(w) && continue
        w[1] == "a" && (a[(parse(Int, w[2]), parse(Int, w[3]))] = parse(BigFloat, w[4]))
        w[1] == "b" && (b[parse(Int, w[2])] = parse(BigFloat, w[3]))
    end
    s = length(b); z = BigFloat[]
    for i in 2:s, j in 1:i-1
        D1MODE[] && i == s && j == 1 && continue
        push!(z, a[(i, j)])
    end
    D1MODE[] || append!(z, [b[i] for i in 2:s]); s, z
end

setprecision(BigFloat, 256)
fn = ARGS[1]
D1MODE[] = ARGS[2] == "d1"      # D(1) parametrization (A only, c_s = 1, b from D(1))
for mf in ARGS[(D1MODE[] ? 3 : 2):end]
    s, z = readm(mf)
    D, _ = load_trees(fn, s); P = build_proj(D)
    nr = sum(size(P.NT[n], 1) for n in 2:D.p)
    g! = (r, y) -> vp_resid!(r, y, D, P, s)
    J = ForwardDiff.jacobian(g!, zeros(BigFloat, nr), z)
    r = zeros(BigFloat, nr); g!(r, z)
    sv = svdvals(Float64.(J))   # J computed in BigFloat at the refined point, SVD in Float64
    lg = log10.(Float64.(max.(sv, big"1e-200")))
    k = argmin(diff(lg))   # largest drop
    println(basename(mf), ": nz=$(length(z)) nres=$nr res=$(Float64(maximum(abs, r))) rank~$k dim~$(length(z) - k) ",
            "sv around gap: ", join([string(round(Float64(x), sigdigits = 2)) for x in sv[max(1, k-1):min(end, k+2)]], " "))
end
