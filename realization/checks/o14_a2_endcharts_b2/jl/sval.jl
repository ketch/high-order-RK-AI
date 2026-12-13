# Checker B2: node eliminant on the compact curves, modulo p.
#   S(k,u) = Res_c^(6,15)(Phi~, H~),  Phi~ = sum_j K_j M~_j c^(j-1),  M~ = M / contM(k),
#   H~ = E~0 E~4^2 - E~1 E~3 E~4 + E~2 E~3^2,  E~ = E / k^2 (Cramer numerators, pivot = coefficient row 7 deleted),
#   R(k) = Res_u^(7, DU)(C, S) = lc_u(C)^DU * prod over the roots u_i of C(k,.) of S(k, u_i).
# engine.jl is the previous checker's modular engine (copied unchanged).
include("engine.jl")
using JSON

const CONTM = Dict(1 => [(2, 2)], 2 => [(2, 0)], 3 => [(2, 0)])   # contM = k^a (k-1)^b
contM(i, k0) = k0^CONTM[i][1][1] * (k0 - 1)^CONTM[i][1][2]

function load_spec(path)
    d = JSON.parsefile(path)
    f = [QP(x) for x in d["f"]]; C = QP(d["C"])
    return d["name"], f, C
end

# S at a shape fv (vector over a field L), with the content values cM, cE (nonzero) at this point
function Sval(fv, cM, cE)
    L = parent(fv[1])
    Kc, c = polynomial_ring(L, "c"; cached=true)
    Q = Qmat(fv)
    M = [m * inv(cM) for m in signedM(Q)]
    Phi = Phipoly(M, Kc)
    E = [e * inv(cE) for e in cramerE(Q, 7, Kc)]
    H = E[1] * E[5]^2 - E[2] * E[4] * E[5] + E[3] * E[4]^2
    return fres(Phi, H, 6, 15)
end

# coefficients of C(k0, u) in u (k0 in K)
function Cu(C::QP, k0, Ku)
    K = parent(k0)
    nb = degs(C)[2]
    cs = [zero(K) for _ in 0:nb]
    for (i, j, n, d) in C.t
        cs[j+1] += coefK(K, n, d) * k0^i
    end
    Ku(cs)
end

# R(k0) with the formal u-degree DU of S; returns nothing if C(k0,.) drops degree or contents vanish
function Rval(i, f, C, k0, DU, Ku)
    K = parent(k0)
    cM = contM(i, k0); cE = k0^2
    (iszero(cM) || iszero(cE)) && return nothing
    Cp = Cu(C, k0, Ku)
    degree(Cp) < degs(C)[2] && return nothing
    val = one(K)
    for (fac, e) in factor(Cp)
        if degree(fac) == 1
            L = K; beta = -coeff(fac, 0) * inv(coeff(fac, 1))
        else
            L, beta = finite_field(fac, "beta")
        end
        fv = [evalQP(x, L(k0), beta) for x in f]
        s = Sval(fv, L(cM), L(cE))
        nv = L === K ? s : norm(s)
        val *= K(nv)^e
    end
    return leading_coefficient(Cp)^DU * val
end
