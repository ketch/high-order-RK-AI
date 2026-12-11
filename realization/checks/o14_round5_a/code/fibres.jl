# Independent exact check of  tau*U = H*C_T  on rational fibres D = D0 of the I-alpha source curve.
# Own construction of tau from the definitions (bb/README.md "Moments of the scalar identity",
# README.md Section 9 one-end parametrization): the opposite plane is the kernel in V_6 of
# B(f,.), B(tf,.), B(Jf,.), B(v,.) with v = D_z f; scale c = common root of the two scale polynomials
# (gcd over the fibre field), NOT ChatGPT's cofactor formula. Fibres are split into irreducible
# factors over Q; every factor field is checked separately.
# Usage: julia fibres.jl data_dir mode lo hi [extra]
#   mode "enum": ChatGPT's enumeration of reduced fractions, indices lo..hi-1
#   mode "list": fractions u/q from file ARGS[3]
include(joinpath(@__DIR__, "common.jl"))

datadir = ARGS[1]
# ---- curve (ia.json normalization), certificate H, U ----
const Cterms = [(parse(Int, a), parse(Int, b), parse(BigInt, v)) for (a, b, v) in split.(readlines(joinpath(datadir, "C_checked.txt")))]
cert = [parse.(BigInt, split(l)) for l in readlines(joinpath(datadir, "identity.txt"))]
@assert length(cert) == 19
const Hco = cert[1]; const Uco = cert[2:19]
if get(ENV, "PERTURB", "0") == "1"      # negative control: change one coefficient of U_5 by one
    Uco[6][100] += 1
    println("NEGATIVE CONTROL: U_5 coefficient of D^99 increased by 1")
end
println("deg H = ", length(Hco) - 1, "; max deg U_j = ", maximum(length.(Uco)) - 1, "; max bits ", maximum(maximum(ndigits.(abs.(r), base=2)) for r in cert))

s_, beta_, n_ = ialpha_source()
Rc_, c_, P_, Q_ = scale_polys(s_, beta_, n_)
Pc = clear_poly(P_); Qc = clear_poly(Q_)

Zt, Tq = polynomial_ring(QQ, :T)
function curve_at(D0)
    co = [zero(QQ) for _ in 0:18]
    for (i, j, v) in Cterms; co[j+1] += QQ(v) * D0^i; end
    Zt(co)
end
evalq(co::Vector{BigInt}, D0) = (r = zero(QQ); for k in length(co):-1:1; r = r * D0 + co[k]; end; r)

# evaluate an element of FF (rational function in D,T) at (D0, theta) in number field K
function evFF(x, D0, th, K)
    num = evaluate(numerator(x), [K(D0), th]); den = evaluate(denominator(x), [K(D0), th])
    @assert !iszero(den) "zero denominator"
    num // den
end

# returns (status, ndeg) ; status :ok, or a symbol describing why the fibre is not accepted
function check_fibre(D0; verbose = false)
    Cp = curve_at(D0)
    degree(Cp) == 18 || return (:degdrop, 0)
    isone(gcd(Cp, derivative(Cp))) || return (:notsquarefree, 0)
    CT_D0 = derivative(Cp)                       # C_T(D0,T), original leading coefficient
    Ufib = Zt([evalq(Uco[j+1], D0) for j in 0:17])
    HD0 = evalq(Hco, D0)
    fac = factor(Cp)
    for (g, e) in fac
        @assert e == 1
        K, th = number_field(g, "th")
        s = evFF(s_, D0, th, K); beta = evFF(beta_, D0, th, K)
        n = Dict(j => evFF(n_[j], D0, th, K) for j in 0:6)
        # common scale: gcd of the two scale polynomials over K
        Kc, cvar = polynomial_ring(K, :c)
        Pk = sum(evaluate(Pc[k+1], [K(D0), th]) * cvar^k for k in 0:length(Pc)-1)
        Qk = sum(evaluate(Qc[k+1], [K(D0), th]) * cvar^k for k in 0:length(Qc)-1)
        gg = gcd(Pk, Qk)
        degree(gg) == 1 || return (Symbol("scalegcd", degree(gg)), 0)
        c = -coeff(gg, 0) // coeff(gg, 1)
        iszero(c) && return (:czero, 0)
        z = 1 - c * th
        m = [c^j * n[j] for j in 1:6]
        f = [K(0); [sum(K(Minv[i, j]) * m[j] for j in 1:6) for i in 1:6]]      # degrees 0..6
        fp = deriv(f)
        v = vadd(vadd(tmul(fp), scal(-z, fp)), scal(z * fp[1], [K(x) for x in Kprime]))   # D_z f
        @assert iszero(v[1])
        rows = [f, tmul(f), Jint(f), v]
        A = zero_matrix(K, 4, 6)
        for (r, p) in enumerate(rows), j in 1:6
            A[r, j] = pair(p, [k == j ? K(1) : K(0) for k in 0:j])
        end
        rank(A) == 4 || return (:rank, 0)
        N = kernel(A; side = :right)          # 6 x 2
        @assert ncols(N) == 2
        Nb = [[K(0); [N[i, k] for i in 1:6]] for k in 1:2]     # opposite basis polynomials
        src = [f, v]
        Hm = zero_matrix(K, 2, 2); Tm = zero_matrix(K, 2, 2)
        for i in 1:2, j in 1:2
            dn = deriv(Nb[i]); da = deriv(src[j])
            Hm[i, j] = pair(dn, src[j]) - K(kappa) * dn[1] * da[1]
            Tm[i, j] = pair(tmul(dn), src[j])
        end
        dH = det(Hm)
        iszero(dH) && return (:Hsingular, 0)
        L = Tm * inv(Hm)
        # (S+I) N_i = t N_i' + N_i - (L N_i)' + (L N_i)'(0) K'
        W = Vector{Vector{typeof(th)}}()
        for i in 1:2
            LN = vadd(scal(L[i, 1], Nb[1]), scal(L[i, 2], Nb[2]))
            dLN = deriv(LN)
            w = vadd(vadd(vadd(tmul(deriv(Nb[i])), Nb[i]), scal(K(-1), dLN)), scal(dLN[1], [K(x) for x in Kprime]))
            push!(W, padto(w, 7, K(0)))
        end
        # coordinates in basis Nb: solve 6x2 system, membership = consistency
        NN = zero_matrix(K, 6, 2); WW = zero_matrix(K, 6, 2)
        for i in 1:6, k in 1:2
            NN[i, k] = Nb[k][i+1]; WW[i, k] = W[k][i+1]
        end
        @assert iszero(W[1][1]) && iszero(W[2][1])
        ok, X = can_solve_with_solution(NN, WW; side = :right)    # WW = NN * X ; column k = coords of W_k
        ok || return (:membership, 0)
        Sm = transpose(X)                                          # row convention: W_i = sum_k Sm[i,k] N_k
        t_ = Sm[1, 1] + Sm[2, 2]
        LS = L * Sm
        b_ = LS[1, 1] + LS[2, 2]
        tau = det(b_ * identity_matrix(K, 2) - t_ * L)
        lhs = tau * Ufib(th)
        rhs = HD0 * CT_D0(th)
        if lhs != rhs
            return (:IDENTITY_FAILS, 0)
        end
    end
    return (:ok, 18)
end

function enum_fractions(lo, hi)   # ChatGPT's enumeration order (exact.cpp), indices lo..hi-1
    out = Tuple{Int,Int}[]; index = 0
    m = 1
    while index < hi
        for v in 1:m
            index >= hi && break
            gcd(m, v) == 1 || continue
            for (a, b) in ((m, v), (v, m))
                index >= hi && break
                m == v && continue
                for sg in (1, -1)
                    index >= hi && break
                    if index >= lo; push!(out, (sg * a, b)); end
                    index += 1
                end
            end
        end
        m += 1
    end
    out
end

mode = ARGS[2]
fr = mode == "enum" ? enum_fractions(parse(Int, ARGS[3]), parse(Int, ARGS[4])) :
     [(parse(Int, a), parse(Int, b)) for (a, b) in split.(readlines(ARGS[3]))]
good = 0; zeros_ = 0
for (u, q) in fr
    t0 = time()
    st, k = check_fibre(QQ(u, q))
    println("D0 = ", u, "/", q, " ", st, " ", round(time() - t0, digits = 2), " s"); flush(stdout)
    st == :IDENTITY_FAILS && println("!!! identity fails at ", u, "/", q)
    if st == :ok; global good += 1; global zeros_ += k; end
end
println("SUMMARY fibres ", length(fr), " accepted ", good, " zeros ", zeros_)
