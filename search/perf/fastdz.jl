# Allocation-free parametrization x(z) with its exact Jacobian dx/dz by forward tangent propagation and
# implicit differentiation of the pivot solves (performance agent, 2026-12-04).
#
# Same map as structured_ns.jl build()/small_fn(): output v = [x (strict lower A row by row, then b);
# consistency M_i a_i - r_i for every stage i >= 2; D(1) = b A - b .* (1 .- c) if D.D1].
# Notation: N = D.nparams; for row i, M_i = phi[ct_i, 1:i-1] (phi[t, j] = elementary weight of small
# tree t at stage j), r_i[t] = c_i^|t| / gamma(t), a_i = A[i, 1:i-1]. The pivot block Mp = M_i[sel, piv]
# is factored once (LU); the tangents of the pivot entries solve
#     Mp d(a_i[piv]) = d(r_i[sel]) - dM_i[sel, :] a_i - M_i[sel, free] d(a_i[free])
# for all N parameter directions at once (N right-hand sides). Tangents are stored parameter-first
# (dX[:, ...] is a contiguous N-vector). DT = (dv/dz)^T (N x length(v)).
# Requires the structured_ns.jl definitions (Design, loaddesign).
using LinearAlgebra

struct DzWork
    N::Int; s::Int; nsm::Int; nx::Int; nv::Int
    c::Vector{Float64}; dc::Matrix{Float64}             # s; N x s
    A::Matrix{Float64}; dA::Array{Float64,3}            # s x s; N x s x s (dA[:, i, j])
    b::Vector{Float64}; db::Matrix{Float64}             # s; N x s
    phi::Matrix{Float64}; dphi::Array{Float64,3}        # nsm x s; N x nsm x s
    G::Vector{Float64}; dG::Matrix{Float64}             # nsm; N x nsm  (G[u] = sum_j a_ij phi[u, j])
    rv::Vector{Float64}; dr::Matrix{Float64}            # r_i for t in ct_i; N x nct
    Mp::Matrix{Float64}; rhs::Vector{Float64}; R::Matrix{Float64}   # pivot block, rhs, np x N tangent rhs
    ipiv::Vector{Int}
    v::Vector{Float64}; DT::Matrix{Float64}             # output and its transposed Jacobian (N x nv)
end

function DzWork(D::Design)
    N = D.nparams; s = D.s; nsm = length(D.tord)
    nx = s * (s - 1) ÷ 2 + s
    ncons = sum(length(D.ct[i]) for i in 2:s)
    nv = nx + ncons + (D.D1 ? s : 0)
    npmax = maximum(length, D.piv); nctmax = maximum(length, D.ct)
    for i in 2:s
        @assert length(D.sel[i]) == length(D.piv[i]) "row $i: pivot block not square"
    end
    DzWork(N, s, nsm, nx, nv, zeros(s), zeros(N, s), zeros(s, s), zeros(N, s, s), zeros(s), zeros(N, s),
           zeros(nsm, s), zeros(N, nsm, s), zeros(nsm), zeros(N, nsm), zeros(nctmax), zeros(N, nctmax),
           zeros(npmax, npmax), zeros(npmax), zeros(npmax, N), zeros(Int, npmax), zeros(nv), zeros(N, nv))
end

"""Fill W.v = small_fn(D, z) and, if deriv, W.DT = (d small_fn / dz)^T. Throws SingularException on an
exactly singular pivot block (as small_fn's `\\`)."""
function smallfn!(W::DzWork, D::Design, z::AbstractVector{Float64}; deriv::Bool = true)
    N, s, nsm = W.N, W.s, W.nsm
    c, dc, A, dA, b, db, phi, dphi, G, dG = W.c, W.dc, W.A, W.dA, W.b, W.db, W.phi, W.dphi, W.G, W.dG
    v, DT = W.v, W.DT
    copyto!(c, D.cfix)
    for i in D.free_nodes
        c[i] = z[D.coff[i]]
    end
    fill!(A, 0.0)
    if deriv
        fill!(dc, 0.0); fill!(dA, 0.0); fill!(dphi, 0.0); fill!(DT, 0.0)
        for i in D.free_nodes
            dc[D.coff[i], i] = 1.0
        end
    end
    @inbounds for t in 1:nsm
        phi[t, 1] = isempty(D.children[t]) ? 1.0 : 0.0
    end
    ox = 0                                       # output position of the A entries
    oc = W.nx                                    # output position of the consistency residuals
    @inbounds for i in 2:s
        ct = D.ct[i]; nct = length(ct); sel = D.sel[i]; piv = D.piv[i]; free = D.free[i]; zo = D.zoff[i]
        ci = c[i]
        for (a, t) in enumerate(ct)
            k = D.tord[t]; W.rv[a] = ci^k / D.tgam[t]
            if deriv
                f = k * ci^(k - 1) / D.tgam[t]
                for n in 1:N
                    W.dr[n, a] = f * dc[n, i]
                end
            end
        end
        for (k, j) in enumerate(free)
            A[i, j] = z[zo[k]]
            deriv && (dA[zo[k], i, j] = 1.0)
        end
        np = length(piv)
        if np > 0
            Mp = view(W.Mp, 1:np, 1:np); rhs = view(W.rhs, 1:np)
            for a in 1:np
                t = ct[sel[a]]
                acc = W.rv[sel[a]]
                for j in free
                    acc -= phi[t, j] * A[i, j]
                end
                rhs[a] = acc
                for bb in 1:np
                    Mp[a, bb] = phi[t, piv[bb]]
                end
            end
            F = lu!(Mp; check = false)
            issuccess(F) || throw(SingularException(findfirst(iszero, diag(F.U))))
            ldiv!(F, rhs)
            for bb in 1:np
                A[i, piv[bb]] = rhs[bb]
            end
            if deriv
                # tangent rhs R[a, :] = dr[sel[a]] - sum_{j<i} dphi[:, t, j] a_ij - sum_{j in free} phi[t, j] dA[:, i, j]
                R = view(W.R, 1:np, :)
                for a in 1:np
                    t = ct[sel[a]]
                    for n in 1:N
                        R[a, n] = W.dr[n, sel[a]]
                    end
                    for j in 1:i-1
                        aij = A[i, j]
                        for n in 1:N
                            R[a, n] -= dphi[n, t, j] * aij
                        end
                    end
                    for j in free
                        ptj = phi[t, j]
                        for n in 1:N
                            R[a, n] -= ptj * dA[n, i, j]
                        end
                    end
                end
                ldiv!(F, R)
                for bb in 1:np, n in 1:N
                    dA[n, i, piv[bb]] = R[bb, n]
                end
            end
        end
        # G[u] = sum_j a_ij phi[u, j] and its tangent
        for u in 1:nsm
            acc = 0.0
            for j in 1:i-1
                acc += A[i, j] * phi[u, j]
            end
            G[u] = acc
            if deriv
                for n in 1:N
                    dG[n, u] = 0.0
                end
                for j in 1:i-1
                    aij = A[i, j]; puj = phi[u, j]
                    @simd for n in 1:N
                        dG[n, u] += aij * dphi[n, u, j] + puj * dA[n, i, j]
                    end
                end
            end
        end
        # consistency M_i a_i - r_i (all trees of ct_i, as small_fn)
        for (a, t) in enumerate(ct)
            oc += 1
            v[oc] = G[t] - W.rv[a]
            if deriv
                for n in 1:N
                    DT[n, oc] = dG[n, t] - W.dr[n, a]
                end
            end
        end
        # phi[t, i] = prod over children u of G[u]
        for t in 1:nsm
            val = 1.0
            if deriv
                for n in 1:N
                    dphi[n, t, i] = 0.0
                end
            end
            for u in D.children[t]
                if deriv
                    gu = G[u]
                    @simd for n in 1:N
                        dphi[n, t, i] = dphi[n, t, i] * gu + val * dG[n, u]
                    end
                end
                val *= G[u]
            end
            phi[t, i] = val
        end
        # A entries of row i into the output
        for j in 1:i-1
            ox += 1
            v[ox] = A[i, j]
            if deriv
                for n in 1:N
                    DT[n, ox] = dA[n, i, j]
                end
            end
        end
    end
    # b from the node-group splits
    fill!(b, 0.0); deriv && fill!(db, 0.0)
    @inbounds for (g, st) in enumerate(D.gstages)
        bo = D.boff[g]; rest = D.gw[g]
        for (k, i) in enumerate(st)
            if k < length(st)
                b[i] = z[bo[k]]; rest -= z[bo[k]]
                deriv && (db[bo[k], i] = 1.0; db[bo[k], st[end]] = -1.0)
            else
                b[i] = rest
            end
        end
    end
    @inbounds for i in 1:s
        ox += 1
        v[ox] = b[i]
        if deriv
            for n in 1:N
                DT[n, ox] = db[n, i]
            end
        end
    end
    @assert ox == W.nx
    if D.D1                                       # (b A)_j - b_j (1 - c_j)
        @inbounds for j in 1:s
            oc += 1
            acc = 0.0
            for i in j+1:s
                acc += b[i] * A[i, j]
            end
            v[oc] = acc - b[j] * (1 - c[j])
            if deriv
                for n in 1:N
                    DT[n, oc] = -db[n, j] * (1 - c[j]) + b[j] * dc[n, j]
                end
                for i in j+1:s
                    bi = b[i]; aij = A[i, j]
                    @simd for n in 1:N
                        DT[n, oc] += db[n, i] * aij + bi * dA[n, i, j]
                    end
                end
            end
        end
    end
    @assert oc == W.nv
    return W
end

"""Column groups for the blocked product JT' * Dzx: Dzx = DT[:, 1:nx]' has, for each parameter column c,
nonzeros only in rows lo[c]:hi[c] (the A entries of the rows at and after the parameter's own row; b
entries only for b parameters). Contiguous columns are grouped greedily under the cost model
time(gemm over rows K, w columns) ~ K (w + 3) (the 3 stands for reading the JT rows)."""
function colgroups(lo::Vector{Int}, hi::Vector{Int})
    groups = Tuple{UnitRange{Int},UnitRange{Int}}[]          # (columns, rows of Dzx)
    cost(r, w) = length(r) * (w + 3)
    c0 = 1; r = lo[1]:hi[1]
    for c in 2:length(lo)
        rm = min(first(r), lo[c]):max(last(r), hi[c]); w = c - c0
        if cost(rm, w + 1) <= cost(r, w) + cost(lo[c]:hi[c], 1)
            r = rm
        else
            push!(groups, (c0:c-1, r)); c0 = c; r = lo[c]:hi[c]
        end
    end
    push!(groups, (c0:length(lo), r))
    return groups
end

"""Fast residual and Jacobian closures (same interface and outputs as make_fj with RK = RevKernel2).
blocked = true: the order-condition rows J = JT' * Dzx are computed by column groups that skip the
structurally zero rows of Dzx (see pattern(); every call asserts that the skipped entries are exactly
zero)."""
function make_fj_fast(D::Design, K::Kernel, RK; blocked::Bool = false)
    W = DzWork(D); nx = W.nx; nt = K.nt; N = D.nparams
    xb = zeros(nx)
    groups = Ref{Any}(nothing)
    function f!(r, z, _ = nothing)
        smallfn!(W, D, z; deriv = false)
        copyto!(xb, 1, W.v, 1, nx)
        resonly!(K, xb)
        @views r[1:nt] .= K.r; @views r[nt+1:end] .= W.v[nx+1:end]; r
    end
    function pattern()
        # Structural superset of the nonzeros of Dzx: a parameter of row i (free entry z_i or node c_i) can
        # only change rows >= i of A (rows are solved in order), never b; b parameters change only b. The
        # dependence of later rows is often zero only up to rounding (pivot solves), so a numerical pattern
        # would be wrong; this one is exact (entries outside it are never written, so they are exact zeros,
        # which j! asserts).
        s = D.s; m = s * (s - 1) ÷ 2
        rowstart(i) = (i - 1) * (i - 2) ÷ 2 + 1
        lo = fill(1, N); hi = fill(nx, N)
        for i in 2:s, c in D.zoff[i]
            lo[c] = rowstart(i); hi[c] = m
        end
        for i in D.free_nodes
            lo[D.coff[i]] = i >= 2 ? rowstart(i) : 1; hi[D.coff[i]] = m
        end
        for bo in D.boff, c in bo
            lo[c] = m + 1; hi[c] = nx
        end
        return colgroups(lo, hi)
    end
    function j!(J, z, _ = nothing)
        blocked && groups[] === nothing && (groups[] = pattern())
        smallfn!(W, D, z; deriv = true)
        copyto!(xb, 1, W.v, 1, nx)
        kernel_rev2!(RK, xb)
        if blocked
            DT = W.DT
            for (cols, rows) in groups[]
                @inbounds for c in cols, i in 1:nx              # fail fast if the pattern is wrong
                    (i in rows) || DT[c, i] == 0 || error("blocked Jacobian: nonzero dx/dz outside the pattern at ($c, $i)")
                end
                mul!(view(J, 1:nt, cols), transpose(view(RK.JT, rows, :)), transpose(view(DT, cols, rows)))
            end
        else
            # J[1:nt, :] = JT' * Dzx with Dzx = DT[:, 1:nx]'
            mul!(view(J, 1:nt, :), transpose(RK.JT), transpose(view(W.DT, :, 1:nx)))
        end
        @views J[nt+1:end, :] .= transpose(W.DT[:, nx+1:end]); J
    end
    nres = nt + W.nv - nx
    return f!, j!, nres, W, groups
end
