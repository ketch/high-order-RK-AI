# Shared Newton-chart code for nvp.jl and ndim.jl (see nvp.jl for the description).
include(joinpath(@__DIR__, "eosearch2r.jl"))

function newton_mul(u::AbstractVector{T}, w::AbstractVector{T}, c::AbstractVector{T}) where {T}
    # u * w in C[t]/(f), Newton basis: sum_k u_k N_k(t) w
    s = length(c)
    acc = u[1] .* w
    v = copy(w)
    for k in 1:s-1
        # v <- (t - c_k) v ; multiplication by t: (t v)_j = c_j v_j + v_{j-1}
        vn = similar(v)
        for j in 1:s
            vn[j] = (c[j] - c[k]) * v[j] + (j > 1 ? v[j-1] : zero(T))
        end
        v = vn
        acc = acc .+ u[k+1] .* v
    end
    acc
end

const FIXC2 = Ref(NaN)   # if not NaN, c_2 is fixed to this value (z[1] ignored)

function newton_tab(z::AbstractVector{T}, s) where {T}
    c = zeros(T, s); c[2:s] .= z[1:s-1]
    isnan(FIXC2[]) || (c[2] = T(FIXC2[]))
    Ah = zeros(T, s, s); Ah[2, 1] = one(T); k = s - 1
    for i in 3:s, j in 2:i-1
        k += 1; Ah[i, j] = z[k]
    end
    bh = zeros(T, s); bh[1] = one(T); bh[2:s] .= z[k+1:k+s-1]
    c, Ah, bh
end

function alpha_of(z::AbstractVector{T}, D::TreeData, s) where {T}
    c, Ah, bh = newton_tab(z, s)
    Ph = [zeros(T, s) for _ in 1:D.nt]
    al = zeros(T, D.nt)
    for t in 1:D.nt
        v = zeros(T, s); v[1] = one(T)
        for ch in D.children[t]
            v = newton_mul(v, Ah * Ph[ch], c)
        end
        Ph[t] = v
        al[t] = sum(bh[i] * v[i] for i in 1:s)
    end
    nothing, nothing, al
end

