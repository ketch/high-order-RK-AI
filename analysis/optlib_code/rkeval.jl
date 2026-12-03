# Generic order-condition residual from rkfast's exported instruction table (0-based indices).
using JSON
struct Tab
    s::Int; p::Int; n::Int
    levels::Vector{NTuple{5,Vector{Int}}}
    sel::Vector{Int}; w::Vector{Float64}
end
function loadtab(s, p)
    d = JSON.parsefile("table_s$(s)_p$(p).json")
    lv = [Tuple(Vector{Int}(v) .+ 1 for v in L) for L in d["levels"]]
    Tab(s, p, d["n"], lv, Vector{Int}(d["selected"]) .+ 1, Float64.(d["gamma"]))
end
nvar(T::Tab) = T.s * (T.s - 1) ÷ 2 + T.s
function unpackx(T::Tab, x::AbstractVector{E}) where {E}
    s = T.s
    A = zeros(E, s, s); q = 0
    for i in 1:s, j in 1:i-1   # row by row, as numpy tril_indices
        q += 1; A[i, j] = x[q]
    end
    return A, x[q+1:q+s]
end
function residual!(r, T::Tab, x::AbstractVector{E}) where {E}
    A, b = unpackx(T, x)
    P = Matrix{E}(undef, T.s, T.n)  # column k = Phi of table entry k
    P[:, 1] .= one(E)
    for (eo, ei, so, sl, sr) in T.levels
        for (o, u) in zip(eo, ei); P[:, o] = A * P[:, u]; end
        for (o, l, rr) in zip(so, sl, sr); P[:, o] = P[:, l] .* P[:, rr]; end
    end
    for (q, t) in enumerate(T.sel)
        r[q] = T.w[q] * sum(b[i] * P[i, t] for i in 1:T.s) - 1
    end
    r
end
residual(T, x) = residual!(similar(x, length(T.sel)), T, x)
loadstarts(s, p) = (M = parse.(Float64, reduce(hcat, split.(readlines("starts_s$(s)_p$(p).txt")))) ; M)  # columns = starts
