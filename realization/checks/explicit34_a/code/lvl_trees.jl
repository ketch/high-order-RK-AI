# Checker A (explicit34_a, 2026-12-12): own tree test of an explicit RK tableau stored as decimals
# ("a i j value" / "b i value", one-based, unlisted entries zero). Written for this check, independent of the
# author's programs and of realization/checks/cgpt_orders33_37_b/own_trees.jl: MPFR BigFloat (not Arb), trees as
# canonical level sequences, exhaustive generation by the Beyer-Hedetniemi successor rule (SIAM J. Comput. 9 (1980)
# 706-712), uniform random trees by an own implementation of Nijenhuis-Wilf RANRUT.
#
# usage: julia lvl_trees.jl FILE P NEX NSAMP SEED [BITS]
#   tests all trees with at most NEX vertices, and NSAMP uniform random trees plus bush and tall tree at every
#   order 1..P+1. Defect of a tree t: d(t) = gamma(t) b.Phi(t) - 1 (order p iff d(t) = 0 for all |t| <= p).
#   Not rigorous (rounding of BigFloat is not tracked); run at two precisions to see the rounding level.
using Random, Printf

file = ARGS[1]; P = parse(Int, ARGS[2]); NEX = parse(Int, ARGS[3]); NSAMP = parse(Int, ARGS[4]); SEED = parse(Int, ARGS[5])
BITS = length(ARGS) >= 6 ? parse(Int, ARGS[6]) : 1200
setprecision(BigFloat, BITS)
println("lvl_trees.jl  file $file  P $P  exhaustive through $NEX  samples $NSAMP  seed $SEED  bits $BITS")

# ---- read tableau ----
ent = Tuple{Int,Int,BigFloat}[]; bd = Dict{Int,BigFloat}()
for l in eachline(file)
    w = split(l); (isempty(w) || startswith(w[1], "#")) && continue
    if w[1] == "a"
        push!(ent, (parse(Int, w[2]), parse(Int, w[3]), parse(BigFloat, w[4])))
    elseif w[1] == "b"
        bd[parse(Int, w[2])] = parse(BigFloat, w[3])
    else
        error("bad line $l")
    end
end
s = maximum(keys(bd))
# optional: PERTREL = relative size of a random perturbation of every nonzero entry (x -> x (1 + PERTREL u), u uniform
# in [-1, 1], own RNG with seed PERTSEED); ZEROBELOW = set every entry with |x| below this value to zero
const PERTREL = parse(BigFloat, get(ENV, "PERTREL", "0")); const ZEROBELOW = parse(BigFloat, get(ENV, "ZEROBELOW", "0"))
if ZEROBELOW > 0
    nz = count(e -> e[3] != 0 && abs(e[3]) < ZEROBELOW, ent) + count(v -> v != 0 && abs(v) < ZEROBELOW, values(bd))
    ent = [(i, j, abs(v) < ZEROBELOW ? zero(BigFloat) : v) for (i, j, v) in ent]
    for k in keys(bd); abs(bd[k]) < ZEROBELOW && (bd[k] = zero(BigFloat)); end
    println("ZEROBELOW $(Float64(ZEROBELOW)): $nz entries set to zero")
end
if PERTREL > 0
    prng = MersenneTwister(parse(Int, get(ENV, "PERTSEED", "99")))
    ent = [(i, j, v * (1 + PERTREL * (2 * BigFloat(rand(prng)) - 1))) for (i, j, v) in ent]
    for k in sort(collect(keys(bd))); bd[k] *= 1 + PERTREL * (2 * BigFloat(rand(prng)) - 1); end
    println("PERTREL $(Float64(PERTREL)): every entry multiplied by 1 + PERTREL u, u uniform in [-1, 1]")
end
const DUMP = get(ENV, "DUMP", "")   # if set: write "order defect levelsequence" for every random tree
@assert all(1 <= j < i <= s for (i, j, _) in ent) "not strictly lower triangular"
rows = [Tuple{Int,BigFloat}[] for _ in 1:s]
for (i, j, v) in ent; v == 0 || push!(rows[i], (j, v)); end
b = BigFloat[get(bd, i, zero(BigFloat)) for i in 1:s]
println("stages $s, nonzero a entries $(sum(length, rows)), nonzero b entries $(count(!iszero, b))")

function Amul(v)
    out = Vector{BigFloat}(undef, s)
    for i in 1:s
        acc = zero(BigFloat)
        for (j, a) in rows[i]; acc += a * v[j]; end
        out[i] = acc
    end
    out
end

# ---- trees as level sequences (root level 1); helpers ----
# subtree end: node i's subtree is i:e-1 with e the first index > i with L[e] <= L[i]
function children(L, i)
    ch = Int[]; j = i + 1
    while j <= length(L) && L[j] > L[i]
        L[j] == L[i] + 1 && push!(ch, j); j += 1
    end
    ch
end
function subend(L, i)
    j = i + 1
    while j <= length(L) && L[j] > L[i]; j += 1; end
    j
end
function gammaL(L)
    g = big(1)
    for i in 1:length(L); g *= subend(L, i) - i; end
    g
end
# canonical form: children's canonical sequences sorted in decreasing lexicographic order (as tuples of levels)
function canon(L, i = 1)
    ch = children(L, i)
    subs = [canon(L, c) for c in ch]
    sort!(subs, rev = true)
    out = [1]
    for t in subs; append!(out, t .+ 1); end
    out
end
const MEMO = Dict{Vector{Int},Vector{BigFloat}}()   # canonical subtree -> A Phi(subtree)
const MEMOMAX = parse(Int, get(ENV, "MEMOMAX", "14"))  # memoize subtrees up to this size
const ONE = [BigFloat(1) for _ in 1:s]
function phi(L)   # L canonical, root at 1
    V = copy(ONE)
    for c in children(L, 1)
        sub = L[c:subend(L, c)-1] .- (L[c] - 1)
        AV = if length(sub) <= MEMOMAX
            get!(() -> Amul(phi(sub)), MEMO, sub)
        else
            Amul(phi(sub))
        end
        V .*= AV
    end
    V
end
defect(L) = gammaL(L) * sum(b .* phi(L)) - 1
# ABSW=1: also the absolute weight W(t) = gamma(t) |b|.Phi_|A|(t) (all entries replaced by their absolute values);
# a relative change eps of every entry changes d(t) by at most about eps |t| W(t) (first order). Dumped as 4th column.
const ABSW = get(ENV, "ABSW", "0") == "1"
const rowsabs = [[(j, abs(a)) for (j, a) in r] for r in rows]
const babs = abs.(b)
const MEMOABS = Dict{Vector{Int},Vector{BigFloat}}()
function Amulabs(v)
    out = Vector{BigFloat}(undef, s)
    for i in 1:s
        acc = zero(BigFloat)
        for (j, a) in rowsabs[i]; acc += a * v[j]; end
        out[i] = acc
    end
    out
end
function phiabs(L)
    V = copy(ONE)
    for c in children(L, 1)
        sub = L[c:subend(L, c)-1] .- (L[c] - 1)
        AV = length(sub) <= MEMOMAX ? get!(() -> Amulabs(phiabs(sub)), MEMOABS, sub) : Amulabs(phiabs(sub))
        V .*= AV
    end
    V
end
absw(L) = gammaL(L) * sum(babs .* phiabs(L))

# ---- tree counts (own recurrence, A000081) ----
NMAX = max(P + 1, NEX); cnt = zeros(BigInt, NMAX + 1); cnt[1] = 1
for n in 1:NMAX
    cnt[n+1] = div(sum(sum(d * cnt[d] for d in 1:k if k % d == 0) * cnt[n-k+1] for k in 1:n), n)
end

fe(x) = @sprintf("%.2e", Float64(x))
t0 = time()
# ---- exhaustive: Beyer-Hedetniemi ----
for n in 1:NEX
    L = collect(1:n); nt = 0; mx = big(0); mn = big(Inf); seen = Set{Vector{Int}}()
    while true
        @assert canon(L) == L "level sequence not canonical"
        d = abs(defect(L)); nt += 1; mx = max(mx, d); mn = min(mn, d)
        n <= 9 && push!(seen, copy(L))
        p = findlast(>(2), L)
        (p === nothing) && break
        q = findlast(i -> L[i] == L[p] - 1, 1:p-1)
        for i in p:n; L[i] = L[i-(p-q)]; end
    end
    @assert nt == cnt[n] "count $nt at order $n, expected $(cnt[n])"
    n <= 9 && @assert length(seen) == nt
    println(@sprintf("EX order %2d trees %6d (A000081 ok)  max|d| %s  min|d| %s  (%.0f s)", n, nt, fe(mx), fe(mn), time() - t0)); flush(stdout)
end

# ---- uniform random trees (Nijenhuis-Wilf RANRUT), returned as nested child lists ----
rng = MersenneTwister(SEED)
function ranrut(n)
    n == 1 && return Any[]
    z = rand(rng, big(1):(n-1)*cnt[n])
    for d in 1:n-1, j in 1:div(n - 1, d)
        z -= d * cnt[d] * cnt[n-j*d]
        if z <= 0
            t = ranrut(n - j * d); u = ranrut(d)
            for _ in 1:j; push!(t, u); end
            return t
        end
    end
    error("ranrut failed")
end
function tolevels(t, lev = 1, out = Int[])
    push!(out, lev); for u in t; tolevels(u, lev + 1, out); end; out
end
t0 = time()
for n in 1:NMAX
    bush = vcat([1], fill(2, n - 1)); tall = collect(1:n)
    trees = [bush, tall]
    for _ in 1:NSAMP; push!(trees, canon(tolevels(ranrut(n)))); end
    @assert all(length(L) == n for L in trees)
    ds = [defect(L) for L in trees]
    if DUMP != ""
        open(DUMP, "a") do io
            for (L, d) in zip(trees, ds)
                println(io, n, " ", @sprintf("%.6e", Float64(d)), " ", join(L, ","), ABSW ? @sprintf(" %.6e", Float64(absw(L))) : "")
            end
        end
    end
    nd = length(Set(trees))
    println(@sprintf("RS order %2d tested %4d distinct %4d  max|d| %s  min|d| %s  bush d %s  tall d %s  (%.0f s)", n, length(ds), nd,
        fe(maximum(abs, ds)), fe(minimum(abs, ds)), @sprintf("%.12e", Float64(ds[1])), fe(ds[2]), time() - t0)); flush(stdout)
end
println("done")
