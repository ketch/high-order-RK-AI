# Julia version of rkjit2.TriJacSlots: residual + Jacobian of the order conditions with the derivative
# buffers dP reused (slot allocation by liveness), for the Kernel of search/structured_ns/structured_ns.jl.
#
# Same arguments and results as resjac! in search/reduced_ns/trijac_kernel.jl, plus:
#   slot[k]  slot holding entry k's dP (entry 1 = trivial tree uses slot 1, kept zero)
#   tpos[k]  row of J for entry k, or 0 if k is not a selected tree
# dP has size (m, s, nslots) instead of (m, s, n). The Jacobian row of a selected tree is written as soon
# as the tree is computed, so its dP slot can be reused afterwards.
#
# assign_slots(kind, out, lft, rgt, n) returns (slot, nslots).
# SlotKernel(K::Kernel) builds the slot data for an existing structured_ns Kernel; kernel_slots!(SK, x)
# fills SK.K.r and SK.K.J exactly as kernel!(K, x) does.

function assign_slots(kind, out, lft, rgt, n)
    L = length(kind)
    last = fill(0, n)
    for idx in 1:L
        last[lft[idx]] = idx
        kind[idx] == 1 && (last[rgt[idx]] = idx)
    end
    slot = fill(0, n); slot[1] = 1
    free = Int[]; nslots = 1
    for idx in 1:L
        k = out[idx]
        if isempty(free)
            nslots += 1; slot[k] = nslots
        else
            slot[k] = pop!(free)
        end
        ops = kind[idx] == 1 ? unique((lft[idx], rgt[idx])) : (lft[idx],)
        for o in ops
            (o != 1 && last[o] == idx) && push!(free, slot[o])
        end
        last[k] == 0 && push!(free, slot[k])
    end
    return slot, nslots
end

function resjac_slots!(r, J, P, dP, x::Vector{T}, s, kind, out, lft, rgt, slot, tpos, w, c0) where {T}
    m = s * (s - 1) ÷ 2
    A = zeros(T, s, s); b = view(x, m+1:m+s)
    q = 0
    @inbounds for i in 1:s, j in 1:i-1
        q += 1; A[i, j] = x[q]
    end
    @inbounds for i in 1:s
        P[i, 1] = one(T)
        for qq in 1:m
            dP[qq, i, 1] = zero(T)
        end
    end
    t1 = tpos[1]
    if t1 > 0                                   # the one-vertex tree
        acc = zero(T)
        @inbounds for i in 1:s
            acc += b[i]; J[t1, m+i] = w[t1]
        end
        r[t1] = w[t1] * acc - c0[t1]
        @inbounds for qq in 1:m
            J[t1, qq] = zero(T)
        end
    end
    @inbounds for idx in eachindex(kind)
        k = out[idx]; p = lft[idx]; sk = slot[k]; sp = slot[p]
        if kind[idx] == 0
            for i in 1:s
                nci = i * (i - 1) ÷ 2
                for qq in 1:nci
                    dP[qq, i, sk] = zero(T)
                end
                acc = zero(T); base = (i - 1) * (i - 2) ÷ 2
                for j in 1:i-1
                    a = A[i, j]
                    acc += a * P[j, p]
                    @simd for qq in 1:(j*(j-1))÷2
                        dP[qq, i, sk] += a * dP[qq, j, sp]
                    end
                    dP[base+j, i, sk] += P[j, p]
                end
                P[i, k] = acc
            end
        else
            rr = rgt[idx]; sr = slot[rr]
            for i in 1:s
                pl = P[i, p]; pr = P[i, rr]
                P[i, k] = pl * pr
                @simd for qq in 1:(i*(i-1))÷2
                    dP[qq, i, sk] = dP[qq, i, sp] * pr + pl * dP[qq, i, sr]
                end
            end
        end
        t = tpos[k]
        if t > 0
            acc = zero(T)
            for i in 1:s
                acc += b[i] * P[i, k]
                J[t, m+i] = w[t] * P[i, k]
            end
            r[t] = w[t] * acc - c0[t]
            for qq in 1:m
                J[t, qq] = zero(T)
            end
            for i in 1:s
                bi = w[t] * b[i]
                for qq in 1:(i*(i-1))÷2
                    J[t, qq] += bi * dP[qq, i, sk]
                end
            end
        end
    end
    return r, J
end

struct SlotKernel{KT}
    K::KT; slot::Vector{Int}; tpos::Vector{Int}; dP::Array{Float64,3}; nslots::Int
end

function SlotKernel(K)
    n = size(K.P, 2)
    slot, nslots = assign_slots(K.kind, K.out, K.lft, K.rgt, n)
    tpos = zeros(Int, n)
    for (t, k) in enumerate(K.sel)
        tpos[k] = t
    end
    SlotKernel(K, slot, tpos, zeros(K.m, K.s, nslots), nslots)
end

kernel_slots!(SK::SlotKernel, x::Vector{Float64}) =
    resjac_slots!(SK.K.r, SK.K.J, SK.K.P, SK.dP, x, SK.K.s, SK.K.kind, SK.K.out, SK.K.lft, SK.K.rgt,
                  SK.slot, SK.tpos, SK.K.w, SK.K.c0)

# ---------------------------------------------------------------- per-tree reverse mode (rkjit2.TriJacRev)
# r and J with one reverse sweep per selected tree over its own evaluation sub-DAG; no dP buffer.
# Memory O(n s + s^2). Same results as resjac!/kernel!.

"""For each selected tree, the instruction indices of its sub-DAG in forward order: nodes[ptr[t]:ptr[t+1]-1]."""
function subdag_lists(kind, out, lft, rgt, n, sel)
    instr_of = zeros(Int, n)
    for idx in eachindex(kind)
        instr_of[out[idx]] = idx
    end
    ptr = [1]; nodes = Int[]
    for k in sel
        seen = Set{Int}(); stack = [k]; lst = Int[]
        while !isempty(stack)
            e = pop!(stack)
            (e == 1 || e in seen) && continue
            push!(seen, e)
            idx = instr_of[e]
            push!(lst, idx)
            push!(stack, lft[idx])
            kind[idx] == 1 && push!(stack, rgt[idx])
        end
        sort!(lst); append!(nodes, lst); push!(ptr, length(nodes) + 1)
    end
    return ptr, nodes
end

function resjac_rev!(r, J, P, LAM, gA, x::Vector{T}, s, kind, out, lft, rgt, sel, w, c0, ptr, nodes) where {T}
    m = s * (s - 1) ÷ 2
    A = zeros(T, s, s); b = view(x, m+1:m+s)
    q = 0
    @inbounds for i in 1:s, j in 1:i-1
        q += 1; A[i, j] = x[q]
    end
    @inbounds for i in 1:s
        P[i, 1] = one(T)
    end
    @inbounds for idx in eachindex(kind)
        k = out[idx]; p = lft[idx]
        if kind[idx] == 0
            for i in 1:s
                acc = zero(T)
                for j in 1:i-1
                    acc += A[i, j] * P[j, p]
                end
                P[i, k] = acc
            end
        else
            rr = rgt[idx]
            for i in 1:s
                P[i, k] = P[i, p] * P[i, rr]
            end
        end
    end
    @inbounds for t in eachindex(sel)
        k = sel[t]; acc = zero(T)
        for i in 1:s
            acc += b[i] * P[i, k]
            J[t, m+i] = w[t] * P[i, k]
        end
        r[t] = w[t] * acc - c0[t]
        a0, a1 = ptr[t], ptr[t+1] - 1
        for u in a0:a1
            e = out[nodes[u]]
            for i in 1:s
                LAM[i, e] = zero(T)
            end
        end
        for i in 1:s
            LAM[i, 1] = zero(T)
            for j in 1:s
                gA[j, i] = zero(T)
            end
        end
        for i in 1:s
            LAM[i, k] = w[t] * b[i]
        end
        for u in a1:-1:a0
            idx = nodes[u]; e = out[idx]; p = lft[idx]
            if kind[idx] == 0
                for i in 1:s
                    li = LAM[i, e]
                    if li != zero(T)
                        @simd for j in 1:i-1          # gA stored transposed: gA[j, i] = dJ/da_ij
                            gA[j, i] += li * P[j, p]
                            LAM[j, p] += li * A[i, j]
                        end
                    end
                end
            else
                rr = rgt[idx]
                for i in 1:s
                    li = LAM[i, e]
                    LAM[i, p] += li * P[i, rr]
                    LAM[i, rr] += li * P[i, p]
                end
            end
        end
        q = 0
        for i in 1:s, j in 1:i-1
            q += 1; J[t, q] = gA[j, i]
        end
    end
    return r, J
end

struct RevKernel{KT}
    K::KT; ptr::Vector{Int}; nodes::Vector{Int}; LAM::Matrix{Float64}; gA::Matrix{Float64}
end

function RevKernel(K)
    n = size(K.P, 2)
    ptr, nodes = subdag_lists(K.kind, K.out, K.lft, K.rgt, n, K.sel)
    RevKernel(K, ptr, nodes, zeros(K.s, n), zeros(K.s, K.s))
end

kernel_rev!(RK::RevKernel, x::Vector{Float64}) =
    resjac_rev!(RK.K.r, RK.K.J, RK.K.P, RK.LAM, RK.gA, x, RK.K.s, RK.K.kind, RK.K.out, RK.K.lft, RK.K.rgt,
                RK.K.sel, RK.K.w, RK.K.c0, RK.ptr, RK.nodes)

# ---------------------------------------------------------------- reverse mode, column-major layout (v2)
# Same results as resjac_rev!/kernel!, with the memory layout fixed for Julia's column-major arrays:
#   * At[j, i] = A[i, j], so the inner loops over j < i read contiguous memory (A[i, j] with j varying
#     is a strided row access in Julia, contiguous in numba's row-major arrays);
#   * the Jacobian is written transposed, JT[q, t] (column t = row t of J), so each tree writes one
#     contiguous column instead of a row of the N x n matrix J with stride N;
#   * only the strict lower part of gA is cleared.
# kernel_rev2!(RK, x) fills RK.JT and RK.K.r; kernel_rev2_J!(RK, x) also copies JT' into K.J (same output
# as kernel!). For J_z = J_x * dx/dz use mul!(Jo, transpose(RK.JT), Dzx) and skip the copy.

function resjac_rev2!(r, JT, P, LAM, gA, At, x::Vector{T}, s, kind, out, lft, rgt, sel, w, c0, ptr, nodes) where {T}
    m = s * (s - 1) ÷ 2
    b = view(x, m+1:m+s)
    q = 0
    @inbounds for i in 1:s
        for j in 1:i-1
            q += 1; At[j, i] = x[q]
        end
        for j in i:s
            At[j, i] = zero(T)
        end
    end
    @inbounds for i in 1:s
        P[i, 1] = one(T)
    end
    @inbounds for idx in eachindex(kind)
        k = out[idx]; p = lft[idx]
        if kind[idx] == 0
            for i in 1:s
                acc = zero(T)
                @simd for j in 1:i-1
                    acc += At[j, i] * P[j, p]
                end
                P[i, k] = acc
            end
        else
            rr = rgt[idx]
            @simd for i in 1:s
                P[i, k] = P[i, p] * P[i, rr]
            end
        end
    end
    @inbounds for t in eachindex(sel)
        k = sel[t]; acc = zero(T); wt = w[t]
        for i in 1:s
            acc += b[i] * P[i, k]
            JT[m+i, t] = wt * P[i, k]
        end
        r[t] = wt * acc - c0[t]
        a0, a1 = ptr[t], ptr[t+1] - 1
        for u in a0:a1
            e = out[nodes[u]]
            @simd for i in 1:s
                LAM[i, e] = zero(T)
            end
        end
        @simd for i in 1:s
            LAM[i, 1] = zero(T)
        end
        for i in 2:s
            @simd for j in 1:i-1
                gA[j, i] = zero(T)
            end
        end
        @simd for i in 1:s
            LAM[i, k] = wt * b[i]
        end
        for u in a1:-1:a0
            idx = nodes[u]; e = out[idx]; p = lft[idx]
            if kind[idx] == 0
                for i in 2:s
                    li = LAM[i, e]
                    if li != zero(T)
                        @simd for j in 1:i-1
                            gA[j, i] += li * P[j, p]
                            LAM[j, p] += li * At[j, i]
                        end
                    end
                end
            else
                rr = rgt[idx]
                @simd for i in 1:s
                    li = LAM[i, e]
                    LAM[i, p] += li * P[i, rr]
                    LAM[i, rr] += li * P[i, p]
                end
            end
        end
        q = 0
        for i in 2:s
            @simd for j in 1:i-1
                JT[q+j, t] = gA[j, i]
            end
            q += i - 1
        end
    end
    return r, JT
end

struct RevKernel2{KT}
    K::KT; ptr::Vector{Int}; nodes::Vector{Int}; LAM::Matrix{Float64}; gA::Matrix{Float64}
    At::Matrix{Float64}; JT::Matrix{Float64}
end

function RevKernel2(K)
    n = size(K.P, 2)
    ptr, nodes = subdag_lists(K.kind, K.out, K.lft, K.rgt, n, K.sel)
    RevKernel2(K, ptr, nodes, zeros(K.s, n), zeros(K.s, K.s), zeros(K.s, K.s), zeros(K.m + K.s, K.nt))
end

kernel_rev2!(RK::RevKernel2, x::Vector{Float64}) =
    resjac_rev2!(RK.K.r, RK.JT, RK.K.P, RK.LAM, RK.gA, RK.At, x, RK.K.s, RK.K.kind, RK.K.out, RK.K.lft,
                 RK.K.rgt, RK.K.sel, RK.K.w, RK.K.c0, RK.ptr, RK.nodes)

function kernel_rev2_J!(RK::RevKernel2, x::Vector{Float64})
    kernel_rev2!(RK, x)
    transpose!(RK.K.J, RK.JT)
    return RK.K.r, RK.K.J
end

# v3: as v2, but the short inner loops of the reverse sweep without @simd and with muladd (experiment).
function resjac_rev3!(r, JT, P, LAM, gA, At, x::Vector{T}, s, kind, out, lft, rgt, sel, w, c0, ptr, nodes) where {T}
    m = s * (s - 1) ÷ 2
    b = view(x, m+1:m+s)
    q = 0
    @inbounds for i in 1:s
        for j in 1:i-1
            q += 1; At[j, i] = x[q]
        end
        for j in i:s
            At[j, i] = zero(T)
        end
    end
    @inbounds for i in 1:s
        P[i, 1] = one(T)
    end
    @inbounds for idx in eachindex(kind)
        k = out[idx]; p = lft[idx]
        if kind[idx] == 0
            for i in 1:s
                acc = zero(T)
                @simd for j in 1:i-1
                    acc += At[j, i] * P[j, p]
                end
                P[i, k] = acc
            end
        else
            rr = rgt[idx]
            @simd for i in 1:s
                P[i, k] = P[i, p] * P[i, rr]
            end
        end
    end
    @inbounds for t in eachindex(sel)
        k = sel[t]; acc = zero(T); wt = w[t]
        for i in 1:s
            acc += b[i] * P[i, k]
            JT[m+i, t] = wt * P[i, k]
        end
        r[t] = wt * acc - c0[t]
        a0, a1 = ptr[t], ptr[t+1] - 1
        for u in a0:a1
            e = out[nodes[u]]
            @simd for i in 1:s
                LAM[i, e] = zero(T)
            end
        end
        @simd for i in 1:s
            LAM[i, 1] = zero(T)
        end
        for i in 2:s
            @simd for j in 1:i-1
                gA[j, i] = zero(T)
            end
        end
        @simd for i in 1:s
            LAM[i, k] = wt * b[i]
        end
        for u in a1:-1:a0
            idx = nodes[u]; e = out[idx]; p = lft[idx]
            if kind[idx] == 0
                for i in 2:s
                    li = LAM[i, e]
                    if li != zero(T)
                        for j in 1:i-1
                            gA[j, i] = muladd(li, P[j, p], gA[j, i])
                            LAM[j, p] = muladd(li, At[j, i], LAM[j, p])
                        end
                    end
                end
            else
                rr = rgt[idx]
                @simd for i in 1:s
                    li = LAM[i, e]
                    LAM[i, p] += li * P[i, rr]
                    LAM[i, rr] += li * P[i, p]
                end
            end
        end
        q = 0
        for i in 2:s
            @simd for j in 1:i-1
                JT[q+j, t] = gA[j, i]
            end
            q += i - 1
        end
    end
    return r, JT
end

kernel_rev3!(RK::RevKernel2, x::Vector{Float64}) =
    resjac_rev3!(RK.K.r, RK.JT, RK.K.P, RK.LAM, RK.gA, RK.At, x, RK.K.s, RK.K.kind, RK.K.out, RK.K.lft,
                 RK.K.rgt, RK.K.sel, RK.K.w, RK.K.c0, RK.ptr, RK.nodes)
