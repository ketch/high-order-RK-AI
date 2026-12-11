# Model for the caterpillar (linear-order) conditions in the "c-free" form, for graded explicit tableaux.
# Stage 1 (level 0, c = 0) is removed: in the normal form b w c (w a word in A, C, start vector c = A 1)
# stage 1 never contributes (c_1 = 0, zero row), and column 1 of A only serves to make A 1 = c, so c is a
# free vector. Unknowns: c_i, b_i for the stages on levels 1..L, and a_ij for level(j) < level(i).
# Conditions: b w xi = tau(w) := int_0^1 Q_{wC}, for words w with |w| <= p-2 (2^(p-1) - 1 conditions; with
# b_1 = 1 - sum b_i this is exactly linear order p). Residual: b w xi / tau(w) - 1.
# Options (ENV): XIFREE=1: start vector xi free (default xi = c, the actual method);
#   JORDAN=1: on each level with 2 stages, C has the block [c1 0; e c2] (allows the confluent closure).
#   BLOCK=1: C has the full real block [c1 f; e c2] (complex-conjugate eigenvalue pairs allowed); XICV=1: xi = C v, v free.
# Filter: keep words with AMIN <= #A(w) <= AMAX and #C(w) <= CMAX (relaxations).
using LinearAlgebra
struct Model
    p::Int; widths::Vector{Int}; lev::Vector{Int}; s::Int
    words::Vector{Tuple{Int,Int}}; nA::Vector{Int}; nC::Vector{Int}; tau::Vector{Float64}; taub::Vector{BigFloat}
    keep::Vector{Int}; apos::Vector{Tuple{Int,Int}}; xifree::Bool; jpairs::Vector{Tuple{Int,Int}}; nz::Int
    block::Bool; xicv::Bool
end
function Model(p, widths; AMIN = 0, AMAX = 99, CMAX = 99, xifree = false, jordan = false, block = false, xicv = false)
    block && (jordan = true)
    lev = reduce(vcat, [fill(k, w) for (k, w) in enumerate(widths)]); s = length(lev)
    words = [(0, -1)]; wlen = [0]; nA = [0]; nC = [0]
    for l in 1:p-2
        for (idx, ln) in enumerate(copy(wlen))
            ln == l - 1 || continue
            for x in (0, 1)
                push!(words, (idx, x)); push!(wlen, l); push!(nA, nA[idx] + x); push!(nC, nC[idx] + 1 - x)
            end
        end
    end
    nw = length(words)
    Q = Vector{Vector{Rational{BigInt}}}(undef, nw); Q[1] = [0, 1]
    for k in 2:nw
        par, x = words[k]; q = Q[par]
        Q[k] = x == 0 ? vcat(big(0)//1, q) : vcat(big(0)//1, [q[i] / i for i in 1:length(q)])
    end
    taur = [sum(q[i] / i for i in 1:length(q)) for q in Q]
    keep = [k for k in 1:nw if AMIN <= nA[k] <= AMAX && nC[k] <= CMAX]
    apos = [(i, j) for i in 1:s for j in 1:s if lev[j] < lev[i]]
    jpairs = Tuple{Int,Int}[]
    if jordan
        for L in 1:length(widths)
            idx = findall(==(L), lev); length(idx) == 2 && push!(jpairs, (idx[1], idx[2]))
        end
    end
    nz = 2s + length(apos) + (xifree || xicv ? s : 0) + (block ? 2 : 1) * length(jpairs)
    Model(p, widths, lev, s, words, nA, nC, Float64.(taur), BigFloat.(taur), keep, apos, xifree, jpairs, nz, block, xicv)
end
function unpack(M::Model, z::AbstractVector{T}) where T
    s = M.s; c = z[1:s]; b = z[s+1:2s]; A = zeros(T, s, s); o = 2s
    for (q, (i, j)) in enumerate(M.apos); A[i, j] = z[o+q]; end
    o += length(M.apos)
    v = (M.xifree || M.xicv) ? z[o+1:o+s] : c; (M.xifree || M.xicv) && (o += s)
    e = z[o+1:o+(M.block ? 2 : 1)*length(M.jpairs)]
    xi = M.xicv ? applyC(M, c, e, v) : v
    c, b, A, xi, e
end
function applyC(M::Model, c, e, x)
    y = c .* x
    np = length(M.jpairs)
    for (k, (i, j)) in enumerate(M.jpairs)
        y[j] += e[k] * x[i]
        M.block && (y[i] += e[np+k] * x[j])
    end
    y
end
function resid(M::Model, z::AbstractVector{T}; all = false) where T
    c, b, A, xi, e = unpack(M, z); nw = length(M.words)
    cols = Vector{Vector{T}}(undef, nw); cols[1] = xi
    for k in 2:nw
        par, x = M.words[k]
        cols[k] = x == 0 ? applyC(M, c, e, cols[par]) : A * cols[par]
    end
    tau = real(T) == BigFloat ? M.taub : M.tau
    ks = all ? (1:nw) : M.keep
    [sum(b .* cols[k]) / tau[k] - 1 for k in ks]
end
# complex version: z real of length 2nz (real parts, then imaginary parts); residual = [real; imag]
function resid_c(M::Model, zr::AbstractVector{T}; all = false) where T
    n = M.nz; zi = zr[n+1:2n]
    if get(ENV, "REALC", "0") == "1"   # nodes real (imaginary parts of c ignored), A, b complex
        zi = vcat(zero(zi[1:M.s]), zi[M.s+1:end])
    end
    zc = Complex.(zr[1:n], zi); r = resid(M, zc; all)
    vcat(real.(r), imag.(r))
end
