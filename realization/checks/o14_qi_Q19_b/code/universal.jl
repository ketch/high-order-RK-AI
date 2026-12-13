# Own construction (from the README definitions) of the seven raw signed cofactors m_0..m_6 of
# Q_2(v) = [v, tv, t^2 v, Jv, tJv, J^2 v] (coefficient rows t^1..t^7, v = sum_{i=1}^5 v_i t^i,
# J = integration from 0), the end polynomial K, and the generic sextic discriminant.
# D(v) = disc_c( sum_{i=0}^6 K_{i+1} m_i(v) c^i ),  D_* = D / (v_1^10 v_5^5).
using Nemo
const RV, vvars = polynomial_ring(QQ, ["v1", "v2", "v3", "v4", "v5"])
const RA, avars = polynomial_ring(QQ, ["a0", "a1", "a2", "a3", "a4", "a5", "a6"])
const Kend = QQ.([1, -27, 225, -825, 1485, -1287, 429])     # K_1..K_7, K = sum K_j t^j

# B(f, g) = int_0^1 f(t) g(1-t) dt for monomials: B(t^i, t^j) = i! j! / (i+j+1)!
Bmon(i, j) = QQ(factorial(big(i)) * factorial(big(j)), factorial(big(i + j + 1)))
function check_K()
    for j in 1:6
        @assert sum(Kend[i] * Bmon(i, j) for i in 1:7) == 0 "B(K, t^$j) != 0"
    end
    @assert sum(Kend) == 1 && Kend[1] == 1        # K(1) = 1, K'(0) = 1
    true
end

function cofactors()
    v = vvars
    # columns as coefficient vectors of t^1..t^7 (index r <-> t^r)
    col(f) = [r <= length(f) ? f[r] : zero(RV) for r in 1:7]
    vt = [k <= 5 ? v[k] : zero(RV) for k in 1:7]                 # v: t^k coefficient v_k
    sh(f) = vcat([zero(RV)], f[1:6])                              # multiply by t
    J(f) = vcat([zero(RV)], [f[r] * QQ(1, r + 1) for r in 1:6])   # t^r -> t^(r+1)/(r+1)
    cols = [vt, sh(vt), sh(sh(vt)), J(vt), sh(J(vt)), J(J(vt))]
    M = [cols[c][r] for r in 1:7, c in 1:6]
    m = elem_type(RV)[]
    for del in 1:7
        rows = [r for r in 1:7 if r != del]
        push!(m, (-1)^(del - 1) * det(matrix(RV, 6, 6, [M[r, c] for r in rows for c in 1:6])))
    end
    m   # m[i+1] = m_i, component t^(i+1)
end

function disc6()
    Ra, = RA, nothing
    Rc, c = polynomial_ring(RA, "c")
    f = sum(avars[i+1] * c^i for i in 0:6)
    r = resultant(f, derivative(f))
    d = divexact(r, avars[7])        # disc = (-1)^(n(n-1)/2) Res(f,f')/a_n, n = 6: sign (-1)^15 = -1
    -d
end
