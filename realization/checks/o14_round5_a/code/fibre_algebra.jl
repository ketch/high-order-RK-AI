# (3) small and multiple fibres of H, and the support identity on the degree-422 base.
# Own method: over K = Q[D]/q for q = 2D^2+3D+2 (e=1) and the sextic (e=2), factor C(delta,T) over K;
# on each factor field L decide: a guard vanishes (T(T-1)(T-D) C_T = 0), or U = 0 (and J = 0 if e=2),
# or else test whether the two scale polynomials have a common nonzero root c in L (if not, the point is
# not a source point). Then on K = Q[D]/F: t* and (T - t*) U = (U_17/C_18) C.
include(joinpath(@__DIR__, "common.jl"))
datadir = ARGS[1]
const Cterms = [(parse(Int, a), parse(Int, b), parse(BigInt, v)) for (a, b, v) in split.(readlines(joinpath(datadir, "C_checked.txt")))]
cert = [parse.(BigInt, split(l)) for l in readlines(joinpath(datadir, "identity.txt"))]
const Hco = cert[1]; const Uco = cert[2:19]
s_, beta_, n_ = ialpha_source()
Rc_, c_, P_, Q_ = scale_polys(s_, beta_, n_)
Pc = clear_poly(P_); Qc = clear_poly(Q_)
Qx, X = polynomial_ring(QQ, :D)

function base_field(co)
    q = Qx(QQ.(co))
    K, d = number_field(q, "d"; check = (degree(q) < 30))
    return K, d, q
end
evalK(co::Vector{BigInt}, d) = (r = zero(parent(d)); for k in length(co):-1:1; r = r * d + co[k]; end; r)
devalK(co::Vector{BigInt}, d) = (r = zero(parent(d)); for k in length(co):-1:2; r = r * d + (k - 1) * co[k]; end; r)

function fibre_polys(K, d)
    KT, T = polynomial_ring(K, :T)
    Cco = [zero(K) for _ in 0:18]; CDco = [zero(K) for _ in 0:18]
    dp = [d^i for i in 0:36]
    for (i, j, v) in Cterms
        Cco[j+1] += v * dp[i+1]
        i > 0 && (CDco[j+1] += i * v * dp[i])
    end
    C = KT(Cco); CD = KT(CDco); CT = derivative(C)
    U = KT([evalK(Uco[j+1], d) for j in 0:17])
    UD = KT([devalK(Uco[j+1], d) for j in 0:17])
    UT = derivative(U)
    J = CT * UD - CD * UT
    return KT, T, C, CT, CD, U, J
end

function small_fibre(co, e)
    K, d, q = base_field(co)
    KT, T, C, CT, CD, U, J = fibre_polys(K, d)
    println("base degree ", degree(q), " e = ", e, ": deg_T C = ", degree(C)); flush(stdout)
    G0 = T * (T - 1) * (T - d) * CT
    r1 = rem(G0 * U, C)
    println("  T(T-1)(T-D) C_T * U mod C == 0: ", iszero(r1)); flush(stdout)
    if e == 2
        r2 = rem(G0 * J, C)
        println("  T(T-1)(T-D) C_T * J mod C == 0: ", iszero(r2)); flush(stdout)
        iszero(r1) && iszero(r2) && return
    else
        iszero(r1) && return
    end
    W = e == 1 ? U : gcd(U, J)
    # R = part of C whose roots avoid all zeros of G0 * W
    R = C
    while true
        g = gcd(R, G0 * W)
        degree(g) == 0 && break
        R = divexact(R, g)
    end
    println("  degree of the part of C with G0 != 0 and ", e == 1 ? "U != 0" : "(U,J) != (0,0)", ": ", degree(R))
    if degree(R) > 0
        # common scale test: Res_c(P,Q) in K[T]
        KTc, cv = polynomial_ring(KT, :c)
        Pk = sum(evaluate(Pc[k+1], [KT(d), T]) * cv^k for k in 0:length(Pc)-1)
        Qk = sum(evaluate(Qc[k+1], [KT(d), T]) * cv^k for k in 0:length(Qc)-1)
        Rs = resultant(Pk, Qk)
        g = gcd(R, Rs)
        println("  deg gcd(R, Res_c(P,Q)) = ", degree(g), degree(g) == 0 ? "  (no common scale: not source points)" : "  !!! needs inspection")
    end
end
if get(ENV, "ONLY_SUPPORT", "0") != "1"
    small_fibre(BigInt[2, 3, 2], 1)
    small_fibre(BigInt[200, -470, 321, 20, -39, -60, 36], 2)
end

# ----- support identity on K = Q[D]/F -----
Fco = parse.(BigInt, split(read(joinpath(datadir, "ia-eliminant.txt"), String)))
t0 = time()
K, d, q = base_field(Fco)
KT, T, C, CT, CD, U, J = fibre_polys(K, d)
flush(stdout)
println("degree-422 base: fibre polynomials built in ", round(time() - t0, digits = 1), " s; C_18 != 0: ", !iszero(coeff(C, 18)), ", U_17 != 0: ", !iszero(coeff(U, 17)))
den = coeff(C, 18) * coeff(U, 17); top = coeff(C, 18) * coeff(U, 16) - coeff(C, 17) * coeff(U, 17)
# t* = top/den ; (T - t*) U = (U_17/C_18) C  <=>  (den T - top) U = U_17^2 C   (no inversion in K)
lhs = (den * T - top) * U
rhs = coeff(U, 17)^2 * C
println("(den*T - top) U == U_17^2 C over Q[D]/F: ", lhs == rhs); flush(stdout)
println("time ", round(time() - t0, digits = 1), " s")
