# Checker B, realization/parallel/conjecture/NOTES.md: own implementation (does not include the note's code).
#
# Caterpillar (linear-problem) order conditions of an explicit RK tableau (A, b), c = A 1, C = diag(c):
#   b^T X_1 X_2 ... X_L 1 = int_0^1 Q_w(t) dt   for every word w = X_1...X_L in {A, C}, L <= p-1,
# with Q evaluated right to left from 1 (A -> integral from 0, C -> multiplication by t). Since C 1 = A 1 only words
# whose rightmost letter is A (and the empty word) are distinct: 2^(p-1) conditions.
# Unknowns z = (a_ij for (i,j) in `free`, then b_1..b_s). Residuals: "rel" r_w = (b w 1)/target_w - 1 (the scaling
# used in the note: target_w = kappa_w/(|w|+1)), "abs" r_w = b w 1 - target_w.
# Jacobian (derivation): d(b^T X_1..X_L 1)/d a_ij = sum over positions k of  u_k[i] v_k[j]  if X_k = A,
# u_k[i] v_k[i] if X_k = C (dc_i/da_ij = 1), with u_k = (b^T X_1..X_(k-1))^T and v_k = X_(k+1)..X_L 1;
# d/db_i = (w 1)_i.
using LinearAlgebra

# words as letter vectors, left to right; 1 = A, 2 = C
function canon_words(p::Int)
    W = [Int8[]]
    for L in 1:p-1, m in 0:2^(L-1)-1
        w = Int8[((m >> (k - 1)) & 1) == 1 ? 2 : 1 for k in 1:L-1]
        push!(w, 1); push!(W, w)
    end
    @assert length(W) == 2^(p - 1)
    W
end
function target(w)
    coef = 1 // big(1); deg = 0
    for X in reverse(w)
        X == 1 && (coef //= (deg + 1))
        deg += 1
    end
    coef // (deg + 1)
end

# ---------- arithmetic modulo a prime (for exact rank bounds) ----------
const PRIME = Ref{Int64}(2305843009213693951)          # 2^61 - 1
struct Zp <: Number
    v::Int64
end
Zp(x::Integer) = Zp(Int64(mod(BigInt(x), PRIME[])))
function Zp(x::Rational{BigInt})
    d = mod(denominator(x), PRIME[]); d == 0 && error("denominator divisible by the prime")
    Zp(mod(numerator(x), PRIME[]) * invmod(d, PRIME[]))
end
Base.:+(a::Zp, b::Zp) = Zp(Int64(mod(Int128(a.v) + b.v, PRIME[])))
Base.:-(a::Zp, b::Zp) = Zp(Int64(mod(Int128(a.v) - b.v, PRIME[])))
Base.:-(a::Zp) = Zp(a.v == 0 ? 0 : PRIME[] - a.v)
Base.:*(a::Zp, b::Zp) = Zp(Int64(mod(Int128(a.v) * b.v, PRIME[])))
Base.zero(::Type{Zp}) = Zp(Int64(0)); Base.one(::Type{Zp}) = Zp(Int64(1))
Base.zero(::Zp) = Zp(Int64(0)); Base.one(::Zp) = Zp(Int64(1))
Base.iszero(a::Zp) = a.v == 0
Base.inv(a::Zp) = Zp(invmod(a.v, PRIME[]))
Base.conj(a::Zp) = a
Base.promote_rule(::Type{Zp}, ::Type{<:Integer}) = Zp
Base.convert(::Type{Zp}, x::Integer) = Zp(x)
Base.convert(::Type{Zp}, x::Zp) = x

function rank_modp(M::Matrix{Zp})
    M = copy(M); m, n = size(M); r = 0
    for col in 1:n
        piv = findfirst(i -> !iszero(M[i, col]), r+1:m)
        piv === nothing && continue
        piv += r; r += 1
        M[r, :], M[piv, :] = M[piv, :], M[r, :]
        iv = inv(M[r, col])
        for i in r+1:m
            iszero(M[i, col]) && continue
            f = M[i, col] * iv
            for j in col:n
                M[i, j] = M[i, j] - f * M[r, j]
            end
        end
        r == m && break
    end
    r
end

# exact rational -> number type T
cvt(::Type{T}, x::Rational{BigInt}) where {T} = T(setprecision(() -> BigFloat(x), BigFloat, 1024))
cvt(::Type{Zp}, x::Rational{BigInt}) = Zp(x)
cvt(::Type{Rational{BigInt}}, x::Rational{BigInt}) = x

# ---------- residuals and Jacobian ----------
struct Prob
    p::Int; s::Int
    free::Vector{Tuple{Int,Int}}
    rowfree::Vector{Vector{Tuple{Int,Int}}}   # row i -> (unknown index e, column j)
    W::Vector{Vector{Int8}}
    tgt::Vector{Rational{BigInt}}
end
function Prob(p, s, free)
    rowfree = [Tuple{Int,Int}[] for _ in 1:s]
    for (e, (i, j)) in enumerate(free)
        push!(rowfree[i], (e, j))
    end
    W = canon_words(p)
    Prob(p, s, free, rowfree, W, [target(w) for w in W])
end
nunk(P::Prob) = length(P.free) + P.s
unpack(P::Prob, z::AbstractVector{T}) where {T} = begin
    A = zeros(T, P.s, P.s)
    for (e, (i, j)) in enumerate(P.free)
        A[i, j] = z[e]
    end
    A, collect(z[length(P.free)+1:end])
end
pack(P::Prob, A, b) = vcat([A[i, j] for (i, j) in P.free], b)

# residual only (cheap: shares suffixes through a recursion over words built by prepending letters)
function residual(P::Prob, z::AbstractVector{T}; mode = :rel) where {T}
    A, b = unpack(P, z); s = P.s; c = A * ones(T, s)
    r = zeros(T, length(P.W))
    for (q, w) in enumerate(P.W)
        v = ones(T, s)
        for k in length(w):-1:1
            v = w[k] == 1 ? A * v : c .* v
        end
        val = dot(b, v)
        r[q] = mode == :rel ? val * cvt(T, 1 / P.tgt[q]) - one(T) : val - cvt(T, P.tgt[q])
    end
    r
end

function resjac(P::Prob, z::AbstractVector{T}; mode = :rel) where {T}
    A, b = unpack(P, z); s = P.s; nf = length(P.free); m = length(P.W)
    c = A * ones(T, s)
    r = zeros(T, m); J = zeros(T, m, nf + s)
    for (q, w) in enumerate(P.W)
        L = length(w)
        V = Vector{Vector{T}}(undef, L + 1)        # V[k] = X_k ... X_L 1, V[L+1] = 1
        V[L+1] = ones(T, s)
        for k in L:-1:1
            V[k] = w[k] == 1 ? A * V[k+1] : c .* V[k+1]
        end
        sc = mode == :rel ? cvt(T, 1 / P.tgt[q]) : one(T)
        val = dot(b, V[1])
        r[q] = mode == :rel ? val * sc - one(T) : val - cvt(T, P.tgt[q])
        for i in 1:s
            J[q, nf+i] = V[1][i] * sc
        end
        u = copy(b)
        for k in 1:L
            vk = V[k+1]
            if w[k] == 1
                for i in 1:s
                    ui = u[i]; iszero(ui) && continue; ui = ui * sc
                    for (e, j) in P.rowfree[i]
                        J[q, e] += ui * vk[j]
                    end
                end
                u = transpose(A) * u
            else
                for i in 1:s
                    t = u[i] * vk[i]; iszero(t) && continue; t = t * sc
                    for (e, _) in P.rowfree[i]
                        J[q, e] += t
                    end
                end
                u = c .* u
            end
        end
    end
    r, J
end

# ---------- GBS tableau (exact) on a schedule ----------
# explicit midpoint rule with n (even) steps, H = 1/n: y_1 = y_0 + H f(y_0) (stage 1 = root),
# y_(k+1) = y_(k-1) + 2H f(y_k); chain stage k (k = 1..n-1) evaluates f(y_k); T_n = y_n. Extrapolation in h^2:
# b = sum_j gamma_j T_(n_j), gamma_j = prod_(i != j) x_i/(x_i - x_j), x_i = 1/n_i^2.
function chain_rows(n)
    H = 1 // big(n)
    ys = Dict{Int,Rational{BigInt}}[Dict{Int,Rational{BigInt}}(), Dict(0 => H)]   # y_0, y_1 (label 0 = root)
    for k in 1:n-1
        d = copy(ys[k]); d[k] = get(d, k, 0 // big(1)) + 2H; push!(ys, d)
    end
    ys    # ys[k+1] = y_k
end

# placement: chains (longest first) on steps 1..d-1 with capacities `widths`; each chain takes the L steps with the
# largest remaining capacity (ties: earlier step first if tie == :early, later if :late, random if an rng is given)
function place_chains(ns, widths; tie = :early, rng = nothing, pad = true)
    cap = copy(widths); d1 = length(widths); place = Dict{Tuple{Int,Int},Int}()
    for jj in sortperm(ns, rev = true)
        L = ns[jj] - 1
        key(k) = (cap[k], rng === nothing ? (tie == :early ? -k : k) : rand(rng))
        avail = [k for k in 1:d1 if cap[k] > 0]
        length(avail) >= L || error("placement failed")
        chosen = sort(sort(avail, by = key, rev = true)[1:L])
        for (kk, st) in enumerate(chosen)
            place[(jj, kk)] = st; cap[st] -= 1
        end
    end
    (pad || all(==(0), cap)) || error("capacity left: $cap")
    place, cap
end

# returns stage steps, exact A, b (extra stages: zero rows, zero weights; fill them later if wanted)
function gbs_tableau(ns, widths; kw...)
    place, cap = place_chains(ns, widths; kw...)
    stages = [(0, (0, 0))]
    for ((jj, kk), st) in place
        push!(stages, (st, (jj, kk)))
    end
    ne = 0
    for k in 1:length(widths), _ in 1:cap[k]
        ne += 1; push!(stages, (k, (-1, ne)))
    end
    sort!(stages)
    s = length(stages); idx = Dict(t[2] => i for (i, t) in enumerate(stages)); step = [t[1] for t in stages]
    A = zeros(Rational{BigInt}, s, s); b = zeros(Rational{BigInt}, s)
    x = [1 // big(n)^2 for n in ns]
    gam = [prod(x[i] / (x[i] - x[j]) for i in eachindex(ns) if i != j; init = 1 // big(1)) for j in eachindex(ns)]
    @assert sum(gam) == 1
    for (jj, n) in enumerate(ns)
        ys = chain_rows(n); lab(l) = l == 0 ? 1 : idx[(jj, l)]
        for kk in 1:n-1, (l, v) in ys[kk+1]
            A[idx[(jj, kk)], lab(l)] += v
        end
        for (l, v) in ys[n+1]
            b[lab(l)] += gam[jj] * v
        end
    end
    for i in 1:s, j in 1:s
        A[i, j] != 0 && @assert step[j] < step[i]
    end
    extras = [i for i in 1:s if stages[i][2][1] == -1]
    step, A, b, extras
end

function schedule_free(step)
    s = length(step)
    [(i, j) for i in 1:s for j in 1:i-1 if step[j] < step[i]]
end

# exact linear-order defects: max |b w 1 - target| over words of length L, for L = 0..pmax-1
function exact_defects(A::Matrix{Rational{BigInt}}, b, pmax)
    s = length(b); c = A * ones(Rational{BigInt}, s)
    out = Rational{BigInt}[]
    for L in 0:pmax-1
        worst = 0 // big(1)
        words = L == 0 ? [Int8[]] : [vcat(Int8[((m >> (k - 1)) & 1) == 1 ? 2 : 1 for k in 1:L-1], Int8(1)) for m in 0:2^(L-1)-1]
        for w in words
            v = ones(Rational{BigInt}, s)
            for k in length(w):-1:1
                v = w[k] == 1 ? A * v : c .* v
            end
            worst = max(worst, abs(dot(b, v) - target(w)))
        end
        push!(out, worst)
    end
    out
end

# read a method file in the "a i j value" / "b i value" layout
function read_method(fn, T)
    a = Tuple{Int,Int,String}[]; bb = Tuple{Int,String}[]
    for ln in eachline(fn)
        (isempty(strip(ln)) || startswith(ln, "#")) && continue
        f = split(ln)
        f[1] == "a" && push!(a, (parse(Int, f[2]), parse(Int, f[3]), f[4]))
        f[1] == "b" && push!(bb, (parse(Int, f[2]), f[3]))
    end
    s = maximum(t[1] for t in bb)
    A = zeros(T, s, s); b = zeros(T, s)
    for (i, j, v) in a
        A[i, j] = T(parse(BigFloat, v))
    end
    for (i, v) in bb
        b[i] = T(parse(BigFloat, v))
    end
    A, b
end
