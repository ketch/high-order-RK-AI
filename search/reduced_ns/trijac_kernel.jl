# resjac! copied verbatim from the Julia-vs-Python agent's /private/tmp/claude-503/-Users-user--claude-spares-spare-KgXpub/d70825b8-55af-4722-ae29-24c74b103486/scratchpad/julia_eval/trijac.jl (lines 5-64)
function resjac!(r, J, P, dP, x::Vector{T}, s, kind, out, lft, rgt, sel, w, c0) where {T}
    m = s * (s - 1) ÷ 2
    A = zeros(T, s, s); b = view(x, m+1:m+s)
    q = 0
    @inbounds for i in 1:s, j in 1:i-1
        q += 1; A[i, j] = x[q]
    end
    @inbounds for i in 1:s
        P[i, 1] = one(T)
    end
    # layout: P[i, k] (stage, tree), dP[qq, i, k] (param fastest)
    @inbounds for idx in eachindex(kind)
        k = out[idx]; p = lft[idx]
        if kind[idx] == 0
            for i in 1:s
                nci = i * (i - 1) ÷ 2         # params in rows 1..i (row u has u-1 params)
                for qq in 1:nci
                    dP[qq, i, k] = zero(T)
                end
                acc = zero(T); base = (i - 1) * (i - 2) ÷ 2
                for j in 1:i-1
                    a = A[i, j]
                    acc += a * P[j, p]
                    @simd for qq in 1:(j*(j-1))÷2
                        dP[qq, i, k] += a * dP[qq, j, p]
                    end
                    dP[base+j, i, k] += P[j, p]
                end
                P[i, k] = acc
            end
        else
            rr = rgt[idx]
            for i in 1:s
                pl = P[i, p]; pr = P[i, rr]
                P[i, k] = pl * pr
                @simd for qq in 1:(i*(i-1))÷2
                    dP[qq, i, k] = dP[qq, i, p] * pr + pl * dP[qq, i, rr]
                end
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
        for qq in 1:m
            J[t, qq] = zero(T)
        end
        for i in 1:s
            bi = w[t] * b[i]
            for qq in 1:(i*(i-1))÷2
                J[t, qq] += bi * dP[qq, i, k]
            end
        end
    end
    return r, J
end
