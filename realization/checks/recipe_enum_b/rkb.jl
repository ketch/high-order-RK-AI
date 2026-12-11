# rkb.jl -- checker B's own tools (written without reading seedprof.py or prof.py).
# Stage errors of an explicit RK method: delta_s(t) = Phi_s(t) - c_s^|t| / gamma(t), with
# Phi_s(t) = sum_j a_sj g_j(t), g_j(t) = prod over the children t_i of t of Phi_j(t_i).
# Two ways to get the span of {delta(t) : |t| = k}:
#   (1) exact enumeration of all rooted trees of order k (gentrees, treevecs);
#   (2) random elements of the spans, using augmented vectors (x, s) in R^(n+1) with x = Phi(t) or g(f),
#       s = 1/gamma(t) or prod 1/gamma(t_i): V_k = {(A g, s/k) : (g, s) in W_(k-1)},
#       W_k = span of (V_j o W_(k-j)), j = 1..k (o: entrywise product), W_0 = {(1, 1)}.
using LinearAlgebra, Random, Printf

function loadmethod(fn)
    as = Tuple{Int,Int,BigFloat}[]; bs = Tuple{Int,BigFloat}[]
    for l in eachline(fn)
        w = split(l)
        isempty(w) && continue
        if w[1] == "a"
            push!(as, (parse(Int, w[2]), parse(Int, w[3]), parse(BigFloat, w[4])))
        elseif w[1] == "b"
            push!(bs, (parse(Int, w[2]), parse(BigFloat, w[3])))
        end
    end
    n = maximum(first, bs)
    @assert length(bs) == n "b lines: $(length(bs)) for $n stages"
    A = [BigFloat(0) for i in 1:n, j in 1:n]; b = [BigFloat(0) for i in 1:n]
    for (i, j, v) in as
        @assert j < i "not explicit: a $i $j"
        A[i, j] = v
    end
    for (i, v) in bs
        b[i] = v
    end
    A, b
end

# rows of A as sparse lists (index, value), zero entries dropped
sparserows(A) = [[(j, A[i, j]) for j in 1:i-1 if !iszero(A[i, j])] for i in 1:size(A, 1)]
function amul(rows, g)
    n = length(rows); out = Vector{BigFloat}(undef, n)
    for i in 1:n
        s = BigFloat(0)
        for (j, a) in rows[i]
            s += a * g[j]
        end
        out[i] = s
    end
    out
end

# ---------- rooted trees: children lists (nonincreasing global indices), orders --------------------
function gentrees(kmax)
    kids = Vector{Vector{Int}}(); ord = Int[]; byord = [Int[] for _ in 1:kmax]
    push!(kids, Int[]); push!(ord, 1); push!(byord[1], 1)
    for k in 2:kmax
        maxidx0 = length(kids)
        cur = Int[]
        function rec(rem, maxidx)
            if rem == 0
                push!(kids, copy(cur)); push!(ord, k); push!(byord[k], length(kids)); return
            end
            for o in min(rem, ord[maxidx]):-1:1
                for idx in Iterators.reverse(byord[o])
                    idx <= maxidx || continue
                    push!(cur, idx); rec(rem - o, idx); pop!(cur)
                end
            end
        end
        rec(k - 1, maxidx0)
    end
    kids, ord, byord
end
const A000081 = [1, 1, 2, 4, 9, 20, 48, 115, 286, 719, 1842, 4766, 12486, 32973, 87811, 235381, 634847, 1721159]

# ---------- random elements of the spans (method (2)) ------------------------------------------
randbig(rng, m) = [BigFloat(randn(rng)) for _ in 1:m]
"""spans(A, kmax; R, rng): returns V[k] (augmented samples of tree vectors, (n+1) x R) and W[k+1] (forests of order k)."""
function spans(A, kmax; R, rng)
    n = size(A, 1); N = n + 1; rows = sparserows(A)
    W = Vector{Matrix{BigFloat}}(undef, kmax + 1); V = Vector{Matrix{BigFloat}}(undef, kmax)
    W[1] = reshape([BigFloat(1) for _ in 1:N], N, 1)
    for k in 1:kmax
        Wp = W[k]; m = size(Wp, 2)
        Vk = Matrix{BigFloat}(undef, N, m)
        for s in 1:m
            Vk[1:n, s] = amul(rows, Wp[1:n, s]); Vk[N, s] = Wp[N, s] / k
        end
        V[k] = Vk
        if k == kmax
            break
        end
        Wk = Matrix{BigFloat}(undef, N, R)
        for s in 1:R
            acc = [BigFloat(0) for _ in 1:N]
            for j in 1:k
                vj = V[j] * randbig(rng, size(V[j], 2)); wj = W[k-j+1] * randbig(rng, size(W[k-j+1], 2))
                acc .+= vj .* wj
            end
            Wk[:, s] = acc
        end
        W[k+1] = Wk
    end
    V, W
end

# ---------- singular values: one-sided Jacobi (Hestenes) on the columns of Y ----------------------
function svals(Y::Matrix{BigFloat}; maxsweep=80)
    # columns are taken as orthogonal when |cos| <= 1e-40: the rank decisions need relative accuracy far below this
    # (gaps of 40-90 orders of magnitude), and columns of very different norms cannot be made more orthogonal than
    # rounding (2^-bits) times the norm ratio, so a tolerance near 2^-bits does not converge.
    X = copy(Y); m, nc = size(X); tol = BigFloat(10)^(-40)
    for sweep in 1:maxsweep
        rot = false
        for p in 1:nc-1, q in p+1:nc
            a = BigFloat(0); b = BigFloat(0); g = BigFloat(0)
            for i in 1:m
                a += X[i, p]^2; b += X[i, q]^2; g += X[i, p] * X[i, q]
            end
            (iszero(g) || abs(g) <= tol * sqrt(a * b)) && continue
            rot = true
            z = (b - a) / (2g); t = (z >= 0 ? 1 : -1) / (abs(z) + sqrt(1 + z^2))
            cs = 1 / sqrt(1 + t^2); sn = cs * t
            for i in 1:m
                xp = X[i, p]; xq = X[i, q]
                X[i, p] = cs * xp - sn * xq; X[i, q] = sn * xp + cs * xq
            end
        end
        rot || return sort([sqrt(sum(abs2, X[:, j])) for j in 1:nc], rev=true)
    end
    println("  WARNING: Jacobi did not converge in $maxsweep sweeps; column norms returned")
    sort([sqrt(sum(abs2, X[:, j])) for j in 1:nc], rev=true)
end
# singular values of the span of the columns of M (rows = stages): Jacobi on M' (columns = stages)
spansv(M) = svals(Matrix(transpose(M)))
rankof(sv, ref, tau) = count(x -> x > tau * ref, sv)
lg(x) = iszero(x) ? -Inf : Float64(log10(abs(x)))
fmtsv(sv, ref) = join([@sprintf("%.1f", lg(x / ref)) for x in sv], " ")
