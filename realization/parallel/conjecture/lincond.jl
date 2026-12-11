# Caterpillar (linear-problem) order conditions of an explicit RK tableau, evaluated by words in A and C.
#
# Linear order p means b w 1 = int_0^1 Q_w for every word w in the letters A, C of length <= p-1, where
# Q_empty = 1, Q_{Aw} = J Q_w (integration from 0), Q_{Cw} = t Q_w; c = A 1, C = diag(c). Since C 1 = A 1, only the
# "canonical" words (empty, or with A as the letter applied first, i.e. the last letter) are distinct: 2^(p-1) of them,
# the same number as the caterpillar trees of order <= p. Q_w = kappa_w t^|w|, so the exact value is kappa_w/(|w|+1).
# Residual (as in psearch.jl, relative): r_w = (b w 1) (|w|+1)/kappa_w - 1.
#
# Unknowns z: the free entries of A (list `free` of (i, j), i > j) followed by all of b.
# Jacobian by prefix rows and suffix columns: for w = u X v (X = A or C),
#   d(b w 1)/d a_ij  gets  (b u)_i (v 1)_j  if X = A,   (b u)_i (v 1)_i  if X = C   (C = diag(A 1)).
# Generic in the number type (Float64 for search, BigFloat for polishing).

struct LinCond
    p::Int; s::Int
    free::Vector{Tuple{Int,Int}}         # free entries of A
    # columns: word list in construction order; col k = letter[k] applied to col parent[k] (1 = the ones vector)
    cpar::Vector{Int}; clet::Vector{Int8}  # letter 1 = A, 2 = C
    # rows: row k = row rpar[k] times letter rlet[k] (row 1 = b)
    rpar::Vector{Int}; rlet::Vector{Int8}
    # conditions: column index, scale (|w|+1)/kappa_w; Jacobian terms (cond, row, col, letter)
    ccol::Vector{Int}; scale::Vector{Float64}
    tc::Vector{Int}; tr::Vector{Int}; tv::Vector{Int}; tl::Vector{Int8}
    words::Vector{String}
end

function LinCond(p::Int, s::Int, free::Vector{Tuple{Int,Int}})
    # columns: canonical words, stored as strings (leftmost letter applied last)
    cwords = String[""]; cpar = Int[0]; clet = Int8[0]; kap = Rational{BigInt}[1]
    cidx = Dict{String,Int}("" => 1)
    frontier = [1]
    for L in 1:p-1
        newf = Int[]
        for k in frontier
            w = cwords[k]
            for (X, lx) in (('A', 1), ('C', 2))
                (w == "" && X == 'C') && continue      # C 1 = A 1: not canonical
                nw = string(X, w)
                push!(cwords, nw); push!(cpar, k); push!(clet, lx)
                kk = kap[k]
                push!(kap, X == 'A' ? kk // (length(w) + 1) : kk)
                cidx[nw] = length(cwords); push!(newf, length(cwords))
            end
        end
        frontier = newf
    end
    @assert length(cwords) == 2^(p - 1)
    # rows: all words u of length <= p-2 (prefixes), row(u) = b u
    rwords = String[""]; rpar = Int[0]; rlet = Int8[0]; ridx = Dict{String,Int}("" => 1)
    frontier = [1]
    for L in 1:p-2
        newf = Int[]
        for k in frontier
            u = rwords[k]
            for (X, lx) in (('A', 1), ('C', 2))
                nu = string(u, X)
                push!(rwords, nu); push!(rpar, k); push!(rlet, lx); ridx[nu] = length(rwords); push!(newf, length(rwords))
            end
        end
        frontier = newf
    end
    ccol = collect(1:length(cwords))
    scale = [Float64((length(cwords[k]) + 1) / kap[k]) for k in ccol]
    tc = Int[]; tr = Int[]; tv = Int[]; tl = Int8[]
    for (ci, w) in enumerate(cwords)
        for k in 1:length(w)
            u = w[1:k-1]; X = w[k]; v = w[k+1:end]
            push!(tc, ci); push!(tr, ridx[u]); push!(tv, cidx[v]); push!(tl, X == 'A' ? 1 : 2)
        end
    end
    LinCond(p, s, free, cpar, clet, rpar, rlet, ccol, scale, tc, tr, tv, tl, cwords)
end

nunk(L::LinCond) = length(L.free) + L.s
ncond(L::LinCond) = length(L.ccol)

function unpack(L::LinCond, z::AbstractVector{T}) where {T}
    s = L.s; A = zeros(T, s, s)
    for (k, (i, j)) in enumerate(L.free)
        A[i, j] = z[k]
    end
    b = z[length(L.free)+1:end]
    A, b
end

function columns(L::LinCond, A::Matrix{T}) where {T}
    s = L.s; c = vec(sum(A, dims = 2)); V = zeros(T, s, length(L.cpar))
    V[:, 1] .= one(T)
    for k in 2:length(L.cpar)
        v = view(V, :, L.cpar[k])
        V[:, k] .= L.clet[k] == 1 ? A * v : c .* v
    end
    V, c
end

function residual!(r::AbstractVector, L::LinCond, z::AbstractVector{T}) where {T}
    A, b = unpack(L, z); V, _ = columns(L, A)
    for (q, k) in enumerate(L.ccol)
        r[q] = (b' * view(V, :, k)) * L.scale[q] - one(T)
    end
    r
end

function resjac!(r::AbstractVector, J::AbstractMatrix, L::LinCond, z::AbstractVector{T}) where {T}
    s = L.s; A, b = unpack(L, z); V, c = columns(L, A)
    R = zeros(T, s, length(L.rpar)); R[:, 1] .= b
    for k in 2:length(L.rpar)
        rr = view(R, :, L.rpar[k])
        R[:, k] .= L.rlet[k] == 1 ? (A' * rr) : (c .* rr)
    end
    nf = length(L.free)
    fill!(J, zero(T))
    for (q, k) in enumerate(L.ccol)
        r[q] = (b' * view(V, :, k)) * L.scale[q] - one(T)
        sc = L.scale[q]
        for i in 1:s
            J[q, nf+i] = V[i, k] * sc
        end
    end
    fi = first.(L.free); fj = last.(L.free)
    @inbounds for t in eachindex(L.tc)
        q = L.tc[t]; ro = L.tr[t]; co = L.tv[t]; sc = L.scale[q]
        if L.tl[t] == 1
            for e in 1:nf
                J[q, e] += R[fi[e], ro] * V[fj[e], co] * sc
            end
        else
            for e in 1:nf
                i = fi[e]
                J[q, e] += R[i, ro] * V[i, co] * sc
            end
        end
    end
    r, J
end

# free entries for a schedule: stage 1 at step 0, widths w_1..w_{d-1}; a_ij free iff step(j) < step(i)
function schedule_free(widths::Vector{Int})
    step = vcat(0, reduce(vcat, [fill(k, w) for (k, w) in enumerate(widths)]))
    s = length(step)
    free = Tuple{Int,Int}[]
    for i in 1:s, j in 1:i-1
        step[j] < step[i] && push!(free, (i, j))
    end
    s, step, free
end

# full x (strict lower A row by row, then b; the layout of psearch.jl) <-> z
function z_to_x(L::LinCond, z)
    A, b = unpack(L, z); s = L.s; x = eltype(z)[]
    for i in 1:s, j in 1:i-1
        push!(x, A[i, j])
    end
    vcat(x, b)
end
function x_to_z(L::LinCond, x)
    s = L.s; m = s * (s - 1) ÷ 2; A = zeros(eltype(x), s, s); q = 0
    for i in 1:s, j in 1:i-1
        q += 1; A[i, j] = x[q]
    end
    vcat([A[i, j] for (i, j) in L.free], x[m+1:m+s])
end
