# Zero-scale groups of round 7 (110 + 12, 80, 24 branches; data: round-7 boundary.json, used as candidates only):
# with our own equations at c = 0, all six rows vanish and the 6x6 Jacobian in (k, X, D, T, s, beta) is a unit on
# the whole residue algebra (Hensel + implicit function theorem: one smooth arc with parameter c per root, so
# v(c) = 1); guards units; the first relevant moment is a unit and the earlier ones vanish exactly where claimed.
# Symbolic part: d/dc of the rows at c = 0 lies in the ideal (n_1), the second derivative in (n_1, n_2) [X], which
# gives v(n_1) >= 2 on the n_1 = 0 group and v(n_1), v(n_2) >= 3 on the n_1 = n_2 = 0 group [P]. Then the
# permutation bounds for v(h) from the o-vectors.
include("base.jl")
include("modalg.jl")

function read_bnd(path)
    out = Dict{String,Dict{String,Vector{BigInt}}}()
    cur = ""
    for l in eachline(path)
        p = split(l)
        if p[1] == "group"
            cur = p[2]; out[cur] = Dict{String,Vector{BigInt}}()
        else
            out[cur][p[1]] = parse.(BigInt, p[2:end])
        end
    end
    out
end
const B = read_bnd(ARGS[1])

# ---- symbolic: derivatives in c at c = 0 ----
d1 = [evaluate(derivative(ROWS[j], VC), [VC], [zero(QR)]) for j in 1:6]
d2 = [evaluate(derivative(derivative(ROWS[j], VC), VC), [VC], [zero(QR)]) for j in 1:6]
n1, n2 = NU[1], NU[2]
inI1 = all(iszero(divrem(x, n1)[2]) for x in d1)
# membership of d2 in (n1, n2): reduce by a Groebner-free route: substitute the coefficients: d2 is linear in n1, n2
# as built (rows are linear in the moments); check d2 with n1 -> 0, n2 -> 0 by recomputing rows with those moments
println("[X] d/dc rows at c = 0 divisible by n_1: ", inI1)
function rows_with(nmod)
    out = typeof(k)[]
    n0 = sum(theta[j] * c^j * nmod[j] for j in 1:6)
    f1 = sum(w_f1[i] * c^i * nmod[i] for i in 1:6)
    J1 = sum(w_J1[i] * c^i * nmod[i] for i in 1:6)
    push!(out, D * (c * T * J1 + (s - 2) * n0 + (1 - c * T) * f1 * QQ(1, 56)) - 2T * n0 - (2 * (s - 3) + b) * nmod[1])
    for j in 2:6
        nn(i) = i == 0 ? n0 : nmod[i]
        push!(out, j * (j - 1) * D * T * nn(j - 2) + j * (D * s - (j + 1) * (D + T)) * nn(j - 1) + ((j + 1) * (j + 2 - s) - b) * nn(j))
    end
    out
end
@assert rows_with(NU) == ROWS
z12 = vcat([zero(QR), zero(QR)], NU[3:6])
d2z = [evaluate(derivative(derivative(r, VC), VC), [VC], [zero(QR)]) for r in rows_with(z12)]
d1z = [evaluate(derivative(r, VC), [VC], [zero(QR)]) for r in rows_with(z12)]
println("[X] with n_1 = n_2 = 0 the first and second c-derivatives of the rows at c = 0 vanish identically: ",
        all(iszero, d1z) && all(iszero, d2z))
z1 = vcat([zero(QR)], NU[2:6])
println("[X] with n_1 = 0 the first c-derivative vanishes identically: ", all(iszero, [evaluate(derivative(r, VC), [VC], [zero(QR)]) for r in rows_with(z1)]))

# ---- modular Hensel verification ----
R0 = [evaluate(ROWS[j], [VC], [zero(QR)]) for j in 1:6]
vars6 = [VK, VX, VD, VT, VS, VB]
for name in ("zero0", "zero1", "zero2", "third")
    g = B[name]
    G = Alg(polyFromAsc(g["h"]))
    el2(key) = haskey(g, key) ? el(G, polyFromAsc(isempty(g[key]) ? [0] : g[key])) : nothing
    kk_ = haskey(g, "k") ? el2("k") : el(G, yv)
    vals = [kk_, el2("x"), el2("D"), el2("T"), el2("s"), el2("beta"), zero(G.A)]
    rz = [evA(G, Prep(r), vals) for r in R0]
    ok = all(iszeroA(G, x) for x in rz)
    J = [evA(G, Prep(derivative(r, v)), vals) for r in R0, v in vars6]
    jok = isunitA(G, detA(G, J))
    nunit = [isunitA(G, evA(G, Prep(NU[j]), vals)) for j in 1:6]
    nzero = [iszeroA(G, evA(G, Prep(NU[j]), vals)) for j in 1:6]
    guards = Dict("k" => k, "k-1" => k - 1, "X" => X, "Delta" => Delta, "D" => D, "T" => T, "E3" => E3, "u" => CC.u, "D-T" => D - T)
    gu = Dict(nm => isunitA(G, evA(G, Prep(f), vals)) for (nm, f) in guards)
    # t: is the k-coordinate separating (distinct k for distinct roots)? char poly of k squarefree
    println("$name: points $(degree(G.h)); rows vanish $ok; Jacobian unit $jok; n_j unit $(Int.(nunit)); n_j zero $(Int.(nzero)); guards units $(sort(collect(gu)))")
end
# ---- permutation bounds ----
function allperms(n)
    n == 1 && return [[1]]
    out = Vector{Vector{Int}}()
    for p in allperms(n - 1), pos in 1:n
        q = copy(p); insert!(q, pos, n); push!(out, q)
    end
    out
end
function permbound(o)
    m = minimum(o)
    rowsb = [o, o, vcat([m], o[1:5]), vcat([m], o[1:5]), vcat([m, m], o[1:4]), vcat([m, m], o[1:4])]
    best = typemax(Int)
    for p in allperms(6)
        best = min(best, sum(rowsb[i][p[i]] for i in 1:6))
    end
    best, m
end
for (nm, o) in (("122 (n1 unit)", [0, 1, 2, 3, 4, 5]), ("80 (n1 = 0)", [2, 1, 2, 3, 4, 5]), ("24 (n1 = n2 = 0)", [3, 4, 2, 3, 4, 5]))
    bnd, m = permbound(o)
    println("[X] o = $o ($nm): raw v(h) >= $bnd, m = $m, local bound $(bnd - 6m)")
end
