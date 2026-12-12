# (Copied again 2026-12-12 to realization/checks/cgpt_order36_147_b/ by checker B of the 147-stage order-36 check; one
# addition: with RELERR given and ALLBALL=1 in the environment, unlisted strictly-lower a_ij and unlisted b_i also get
# the radius RELERR, instead of staying exactly zero.)
# Own check (checker B, 2026-12-12; copied from realization/checks/cgpt_orders33_37_b/ and extended only by the count
# "excl0" of defect enclosures that exclude zero, printed on the EX and RS lines, and by the option SHOWEXCL=1 in the
# environment, which prints the order-(P+1) trees whose enclosure excludes zero) of the order conditions of an explicit Runge-Kutta tableau stored as decimals
# ("a i j value" / "b i value", one-based, unlisted entries zero). Written independently of the cgpt/ code and of
# realization/checks/tools/. Ball arithmetic (Arb through Nemo), so every printed defect is a rigorous enclosure for
# the tableau whose entries are the balls read from the file.
#
# usage: julia own_trees.jl FILE P NEX NSAMP SEED [RELERR [QMIN]]
#   P      claimed order; orders 1..P+1 are tested
#   NEX    all rooted trees through order NEX are tested (exhaustive)
#   NSAMP  uniformly random rooted trees (Nijenhuis-Wilf RANRUT) per order 1..P+1, plus the bush and the tall tree
#   RELERR if given (e.g. 1e-103), every listed entry x becomes the ball x +/- RELERR*max(1,|x|) (the stated error
#          bound of the export); unlisted entries stay exactly zero. Default: the decimals themselves.
#   QMIN   first order of the random samples (default 1)
# Defect of a tree t: d(t) = gamma(t) * b.Phi(t) - 1, where Phi(t) = prod over children u of A Phi(u) (entrywise),
# Phi(single vertex) = 1, gamma(t) = |t| prod gamma(u). Order p holds iff d(t) = 0 for all t with |t| <= p.
using Nemo, Random, Printf

const PREC = parse(Int, get(ENV, "PREC", "1000"))
const R = ArbField(PREC)

file = ARGS[1]; p = parse(Int, ARGS[2]); nex = parse(Int, ARGS[3]); nsamp = parse(Int, ARGS[4]); seed = parse(Int, ARGS[5])
relerr = length(ARGS) >= 6 ? ARGS[6] : "0"; qmin = length(ARGS) >= 7 ? parse(Int, ARGS[7]) : 1
println("file $file  claimed order $p  exhaustive through $nex  samples/order $nsamp  seed $seed  input relerr $relerr  prec $PREC bits")

# ---------- read and check the structure ----------
aent = Dict{Tuple{Int,Int},String}(); bent = Dict{Int,String}(); nhead = 0
for line in eachline(file)
    w = split(line)
    isempty(w) && continue
    if startswith(w[1], "#"); global nhead += 1; continue; end
    if w[1] == "a"
        @assert length(w) == 4 "bad line: $line"
        i, j = parse(Int, w[2]), parse(Int, w[3])
        @assert !haskey(aent, (i, j)) "duplicate a $i $j"
        aent[(i, j)] = w[4]
    elseif w[1] == "b"
        @assert length(w) == 3 "bad line: $line"
        i = parse(Int, w[2]); @assert !haskey(bent, i) "duplicate b $i"
        bent[i] = w[3]
    else
        error("unknown line: $line")
    end
end
s = max(maximum(i for (i, j) in keys(aent)), maximum(keys(bent)))
nonexpl = [(i, j) for (i, j) in keys(aent) if !(1 <= j < i <= s)]
println("stages s = $s; header lines $nhead; a entries listed $(length(aent)); b entries listed $(length(bent))")
println("entries on or above the diagonal or out of range: $(length(nonexpl))  => ", isempty(nonexpl) ? "strictly lower triangular (explicit)" : "NOT EXPLICIT $nonexpl")
@assert isempty(nonexpl)
println("row 1 entries: $(count(k -> k[1] == 1, keys(aent)))")
println("b indices listed: min $(minimum(keys(bent))) max $(maximum(keys(bent)))")

isz(str) = parse(BigFloat, str; base = 10) == 0
setprecision(BigFloat, 600)
tiny = [(k, v) for (k, v) in aent if !isz(v) && abs(parse(BigFloat, v)) < big"1e-100"]
tinyb = [(k, v) for (k, v) in bent if !isz(v) && abs(parse(BigFloat, v)) < big"1e-100"]
println("listed zeros: a $(count(v -> isz(v), values(aent))), b $(count(v -> isz(v), values(bent)))")
println("nonzero entries below 1e-100 in absolute value: a $(length(tiny)), b $(length(tinyb))",
        isempty(tiny) ? "" : "; e.g. a$(first(tiny)[1]) = $(first(tiny)[2][1:min(end,25)])...; magnitudes in [" *
        @sprintf("%.3e, %.3e", Float64(minimum(abs(parse(BigFloat, v)) for (k, v) in tiny)), Float64(maximum(abs(parse(BigFloat, v)) for (k, v) in tiny))) * "]")
used = falses(s)
for ((i, j), v) in aent; isz(v) || (used[j] = true); end
for (i, v) in bent; isz(v) || (used[i] = true); end
println("stages whose increment is never used (all a_{k,i} and b_i zero): ", findall(.!used))
usedbig = falses(s)   # ignoring entries below 1e-100
for ((i, j), v) in aent; (isz(v) || abs(parse(BigFloat, v)) < big"1e-100") || (usedbig[j] = true); end
for (i, v) in bent; (isz(v) || abs(parse(BigFloat, v)) < big"1e-100") || (usedbig[i] = true); end
println("stages unused if entries below 1e-100 are set to zero: ", findall(.!usedbig))
println(@sprintf("max |a| = %.4e  max |b| = %.4e", Float64(maximum(abs(parse(BigFloat, v)) for v in values(aent))),
                 Float64(maximum(abs(parse(BigFloat, v)) for v in values(bent)))))

# ---------- balls ----------
rel = R(relerr)
function toball_any(str)   # in RELERR mode listed zeros also get the radius RELERR
    relerr == "0" && return R(str)
    x = R(str); return ball(x, rel * max(R(1), abs(x)))
end
A = zero_matrix(R, s, s)
const ALLBALL = relerr != "0" && get(ENV, "ALLBALL", "0") == "1"   # also unlisted strictly-lower a_ij and unlisted b_i get radius RELERR
for i in 2:s, j in 1:i-1; ALLBALL && (A[i, j] = toball_any("0")); end
for ((i, j), v) in aent; A[i, j] = toball_any(v); end
bt = zero_matrix(R, 1, s)
for i in 1:s; ALLBALL && (bt[1, i] = toball_any("0")); end
for (i, v) in bent; bt[1, i] = toball_any(v); end
println("ball mode: ", relerr == "0" ? "decimals as given" : (ALLBALL ? "radius RELERR*max(1,|x|) on every strictly-lower a_ij and every b_i (listed or not)" : "radius RELERR*max(1,|x|) on listed entries; unlisted entries exactly zero"))
one = matrix(R, s, 1, [R(1) for _ in 1:s])
c = A * one
cm = [BigFloat(midpoint(c[i, 1])) for i in 1:s]
println(@sprintf("nodes c = A1: min %.6f max %.6f; c_s = %.15f; b.1 - 1 = ", Float64(minimum(cm)), Float64(maximum(cm)), Float64(cm[end])), (bt * one)[1, 1] - 1)

ub(x) = BigFloat(abs(midpoint(x)) + radius(x))                       # upper bound of |x|
lb(x) = contains_zero(x) ? big(0.0) : BigFloat(abs(midpoint(x)) - radius(x))   # lower bound of |x|
fmt(x) = @sprintf("%.2e", Float64(x))
ew(X, Y) = matrix(R, s, 1, [X[i, 1] * Y[i, 1] for i in 1:s])
defect(V, g) = R(g) * (bt * V)[1, 1] - 1

# ---------- exhaustive: all trees through order nex ----------
A000081 = [1, 1, 2, 4, 9, 20, 48, 115, 286, 719, 1842, 4766, 12486, 32973, 87811, 235381]
ordr = Int[]; maxc = Int[]; gam = BigInt[]; Vs = Any[]; AVs = Any[]
push!(ordr, 1); push!(maxc, 0); push!(gam, 1); push!(Vs, one); push!(AVs, c)
t0 = time()
function report_ex(n, ds)
    println(@sprintf("EX order %2d trees %6d  max|d| <= %s  max radius %s  min|d| >= %s  excl0 %d  (%.0f s)", n, length(ds),
            fmt(maximum(ub, ds)), fmt(maximum(x -> BigFloat(radius(x)), ds)), fmt(minimum(lb, ds)), count(x -> !contains_zero(x), ds), time() - t0))
end
report_ex(1, [defect(one, 1)])
byorder = Dict(1 => [1])
for n in 2:nex
    ds = Any[]; new = Int[]
    for ci in 1:length(ordr)
        oc = ordr[ci]; oc <= n - 1 || continue
        for ri in get(byorder, n - oc, Int[])
            maxc[ri] <= ci || continue
            g = n * div(gam[ri], ordr[ri]) * gam[ci]
            V = ew(Vs[ri], AVs[ci])
            push!(ds, defect(V, g))
            if n <= nex - 1
                push!(ordr, n); push!(maxc, ci); push!(gam, g); push!(Vs, V); push!(AVs, A * V); push!(new, length(ordr))
            end
        end
    end
    @assert length(ds) == A000081[n] "tree count at order $n: $(length(ds))"
    byorder[n] = new
    report_ex(n, ds)
end

# ---------- random trees (RANRUT, uniform over unlabeled rooted trees with n vertices) ----------
an = zeros(BigInt, p + 2); an[1] = 1
for n in 1:p+1   # a_{n+1} = (1/n) sum_{k=1}^n (sum_{d|k} d a_d) a_{n-k+1}
    an[n+1] = div(sum(sum(d * an[d] for d in 1:k if k % d == 0) * an[n-k+1] for k in 1:n), n)
end
@assert an[1:min(end, 16)] == A000081[1:min(length(an), 16)]
rng = MersenneTwister(seed)
function ranrut(n)
    n == 1 && return Any[]
    z = rand(rng, big(1):(n-1)*an[n]); acc = big(0)
    for d in 1:n-1, j in 1:div(n - 1, d)
        acc += d * an[d] * an[n-j*d]
        if z <= acc
            T1 = ranrut(n - j * d); T2 = ranrut(d)
            return vcat(T1, Any[T2 for _ in 1:j])
        end
    end
    error("ranrut: no choice (n = $n)")
end
key(t) = "(" * join(sort([key(u) for u in t])) * ")"
nverts(t) = 1 + sum((nverts(u) for u in t); init = 0)
gamma(t) = nverts(t) * prod((gamma(u) for u in t); init = big(1))
function phiv(t, memo)   # returns Phi(t)
    k = key(t); haskey(memo, k) && return memo[k]
    V = one
    for u in t
        ku = "A" * key(u)
        AV = get!(memo, ku) do; A * phiv(u, memo); end
        V = ew(V, AV)
    end
    memo[k] = V; return V
end
bush(n) = Any[Any[] for _ in 1:n-1]
tall(n) = n == 1 ? Any[] : Any[tall(n - 1)]
t0 = time()
for n in qmin:p+1
    ds = Any[]; seen = Set{String}()
    for t in vcat(Any[bush(n), tall(n)], Any[ranrut(n) for _ in 1:nsamp])
        @assert nverts(t) == n
        push!(seen, key(t))
        push!(ds, defect(phiv(t, Dict{String,Any}()), gamma(t)))
        if haskey(ENV, "SHOWEXCL") && n == p + 1 && !contains_zero(ds[end])   # print trees whose enclosure excludes 0
            println("  excl0 tree ", key(t), "  d in [", fmt(BigFloat(midpoint(ds[end])) - BigFloat(radius(ds[end]))), ", ",
                    fmt(BigFloat(midpoint(ds[end])) + BigFloat(radius(ds[end]))), "]")
        end
    end
    db = ds[1]
    println(@sprintf("RS order %2d tested %4d distinct %4d of %s  max|d| <= %s  max radius %s  min|d| >= %s  ", n, length(ds), length(seen),
            string(an[n]), fmt(maximum(ub, ds)), fmt(maximum(x -> BigFloat(radius(x)), ds)), fmt(minimum(lb, ds))),
            "excl0 $(count(x -> !contains_zero(x), ds))  bush d in ",
            @sprintf("[%.12e, %.12e]", Float64(BigFloat(midpoint(db)) - BigFloat(radius(db))), Float64(BigFloat(midpoint(db)) + BigFloat(radius(db)))),
            @sprintf("  (%.0f s)", time() - t0))
    flush(stdout)
end
println("done")
