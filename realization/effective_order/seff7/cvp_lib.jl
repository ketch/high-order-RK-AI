# Shared code for cvp.jl and cref.jl: the VP residual of ../eosearch2.jl with a holomorphic alpha for complex input.
include(joinpath(@__DIR__, "..", "eosearch2.jl"))

# eosearch2.jl computes alpha(t) = dot(b, Phi(t)), which conjugates b for complex numbers; for complex arguments
# use the bilinear form b^T Phi(t) instead (otherwise the residual is not holomorphic).
function alpha_of(z::AbstractVector{T}, D::TreeData, s) where {T<:Complex}
    A, b = tableau_of(z, s)
    Phi = ones(T, s, D.nt); APhi = zeros(T, s, D.nt); al = zeros(T, D.nt)
    for t in 1:D.nt
        for c in D.children[t]
            @views Phi[:, t] .*= APhi[:, c]
        end
        @views mul!(APhi[:, t], A, Phi[:, t])
        al[t] = sum(b[i] * Phi[i, t] for i in 1:s)
    end
    A, b, al
end

