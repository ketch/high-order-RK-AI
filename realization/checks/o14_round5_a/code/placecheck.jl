# (4) Opposite tests at the points above the roots of F, modulo p = 1,000,003 (own implementation).
# For each irreducible factor phi of F mod p (degrees 1,2,4,81,128,206 claimed), work in F_p[D]/phi with
# delta = class of D: T = t*(delta), c = unique common root of the scale polynomials, the opposite plane,
# L, S, tau, the two eigenvalues, both left eigenvectors g, the opposite scalar identity, twelve joint
# moments, and the II-beta polynomials r(X), q(X) of README Section 3. Every division is asserted to be by
# a nonzero element (so the computation is the reduction of the characteristic-0 one at that place).
include(joinpath(@__DIR__, "common.jl"))
datadir = ARGS[1]
const p = 1000003
const Cterms = [(parse(Int, a), parse(Int, b), parse(BigInt, v)) for (a, b, v) in split.(readlines(joinpath(datadir, "C_checked.txt")))]
cert = [parse.(BigInt, split(l)) for l in readlines(joinpath(datadir, "identity.txt"))]
const Uco = cert[2:19]
s_, beta_, n_ = ialpha_source()
Rc_, c_, P_, Q_ = scale_polys(s_, beta_, n_)
Pc = clear_poly(P_); Qc = clear_poly(Q_)
Fco = parse.(BigInt, split(read(joinpath(datadir, "ia-eliminant.txt"), String)))
Dcmodel = [(parse(Int, a), parse(Int, b), parse(BigInt, v)) for (a, b, v) in split.(readlines(joinpath(datadir, "Dc_model_1.txt")))]

nz(x, what) = (iszero(x) && error("zero denominator: " * what); x)
evalF(co::Vector{BigInt}, d) = (r = zero(parent(d)); for k in length(co):-1:1; r = r * d + co[k]; end; r)
function evQQR(x, a, b)          # x in QQR with p-integral coefficients
    r = zero(parent(a))
    for (cf, ev) in zip(coefficients(x), exponent_vectors(x))
        den = denominator(cf); nz(parent(a)(den), "coefficient denominator")
        r += parent(a)(numerator(cf)) // parent(a)(den) * a^ev[1] * b^ev[2]
    end
    r
end
evFF(x, a, b) = evQQR(numerator(x), a, b) // nz(evQQR(denominator(x), a, b), "FF denominator")
liftq(Kf, x::QQFieldElem) = Kf(numerator(x)) // nz(Kf(denominator(x)), "rational denominator")

function Dz(f, z, Kf)           # (t - z) f' + z f'(0) K'
    fp = deriv(f)
    vadd(vadd(tmul(fp), scal(-z, fp)), scal(z * fp[1], [liftq(Kf, x) for x in Kprime]))
end

function plane_ops(f, v, Kf)   # opposite plane (kernel of B(f,.),B(tf,.),B(Jf,.),B(v,.)), L, S+I
    A = zero_matrix(Kf, 4, 6)
    for (r, q) in enumerate([f, tmul(f), Jint(f), v]), j in 1:6
        A[r, j] = pair(q, [k == j ? one(Kf) : zero(Kf) for k in 0:j])
    end
    rank(A) == 4 || error("four-row rank fails")
    N = kernel(A; side = :right); @assert ncols(N) == 2
    Nb = [[zero(Kf); [N[i, k] for i in 1:6]] for k in 1:2]
    src = [f, v]
    Hm = zero_matrix(Kf, 2, 2); Tm = zero_matrix(Kf, 2, 2)
    for i in 1:2, j in 1:2
        dn = deriv(Nb[i]); da = deriv(src[j])
        Hm[i, j] = pair(dn, src[j]) - liftq(Kf, kappa) * dn[1] * da[1]
        Tm[i, j] = pair(tmul(dn), src[j])
    end
    nz(det(Hm), "det H")
    L = Tm * inv(Hm)
    NN = zero_matrix(Kf, 6, 2); WW = zero_matrix(Kf, 6, 2)
    for i in 1:2
        LN = vadd(scal(L[i, 1], Nb[1]), scal(L[i, 2], Nb[2])); dLN = deriv(LN)
        w = padto(vadd(vadd(vadd(tmul(deriv(Nb[i])), Nb[i]), scal(-one(Kf), dLN)), scal(dLN[1], [liftq(Kf, x) for x in Kprime])), 7, zero(Kf))
        @assert iszero(w[1])
        for r in 1:6; NN[r, i] = Nb[i][r+1]; WW[r, i] = w[r+1]; end
    end
    ok, X = can_solve_with_solution(NN, WW; side = :right)
    ok || error("membership fails")
    Sm = transpose(X)
    return Nb, L, Sm
end

# II-beta necessary polynomials (README Section 3) from physical moments m[1..6]
function iibeta(m, Kf)
    Rx, X = polynomial_ring(Kf, :X)
    h = [m[j+1] - X * m[j] for j in 1:5]
    Dd = h[1] * h[3] - h[2]^2; Sd = h[1] * h[4] - h[2] * h[3]; Pd = h[2] * h[4] - h[3]^2
    r = Dd * h[5] - Sd * h[4] + Pd * h[3]
    Aq = 6 * Dd * h[5] - 10 * Pd * h[3]; Bq = -15 * Dd * h[4] + 10 * Sd * h[3]
    G = 4 * Dd * m[6] - 6 * Sd * m[5] + 10 * Pd * m[4]; E = -3 * Dd * m[5] + 5 * Sd * m[4] - 10 * Pd * m[3]
    q = Aq * E - Bq * G
    return r, q, X
end

function check_point(Kf, d; verbose = false)
    # T = t*(delta)
    C = [zero(Kf) for _ in 0:18]
    for (i, j, v) in Cterms; C[j+1] += Kf(v) * d^i; end
    U = [evalF(Uco[j+1], d) for j in 0:17]
    T = (C[19] * U[17] - C[18] * U[18]) // nz(C[19] * U[18], "C18 U17")
    Cval = sum(C[j+1] * T^j for j in 0:18)
    Uval = sum(U[j+1] * T^j for j in 0:17)
    CTval = sum(j * C[j+1] * T^(j-1) for j in 1:18)
    out = Dict{String,Any}()
    out["C(D,t*)=0"] = iszero(Cval); out["U(D,t*)!=0"] = !iszero(Uval); out["C_T!=0"] = !iszero(CTval)
    nz(d * T * (d - 1) * (T - 1) * (d - T), "node guards")
    # scale: common root of P, Q
    Rc, cv = polynomial_ring(Kf, :c)
    Pk = sum(evQQR(Pc[k+1], d, T) * cv^k for k in 0:length(Pc)-1)
    Qk = sum(evQQR(Qc[k+1], d, T) * cv^k for k in 0:length(Qc)-1)
    out["deg P full (6)"] = degree(Pk) == 6
    gg = gcd(Pk, Qk)
    degree(gg) == 1 || error("scale gcd degree $(degree(gg))")
    c = -coeff(gg, 0) // coeff(gg, 1); nz(c, "c")
    # (D,c) model vanishes
    out["R(D,c)=0"] = iszero(sum(Kf(v) * d^i * c^j for (i, j, v) in Dcmodel))
    s = evFF(s_, d, T); beta = evFF(beta_, d, T)
    n = Dict(j => evFF(n_[j], d, T) for j in 0:6)
    z = 1 - c * T; y = 1 - c * d
    m = [c^j * n[j] for j in 1:6]
    f = [zero(Kf); [sum(liftq(Kf, Minv[i, j]) * m[j] for j in 1:6) for i in 1:6]]
    v = Dz(f, z, Kf)
    u = vadd(v, scal(s, f))
    # local scalar identity (D_y + I) u = beta f
    lhs = vadd(Dz(u, y, Kf), u)
    out["source identity (D_y+I)(D_z f+sf)=beta f"] = all(iszero, vadd(lhs, scal(-beta, f)))
    Nb, L, Sm = plane_ops(f, v, Kf)
    tS = Sm[1, 1] + Sm[2, 2]; LS = L * Sm; bS = LS[1, 1] + LS[2, 2]
    tau = det(bS * identity_matrix(Kf, 2) - tS * L)
    out["tau=0"] = iszero(tau)
    nz(tS, "t = tr(S+I)")
    w = bS // tS; Yv = (L[1, 1] + L[2, 2]) - w
    nz(w - Yv, "distinct eigenvalues")
    out["w eigenvalue"] = iszero(det(L - w * identity_matrix(Kf, 2)))
    # left eigenvectors x L = mu x ; g = x1 N1 + x2 N2 normalized g_1 = 1
    function lefteig(mu)
        M = L - mu * identity_matrix(Kf, 2)
        x = iszero(M[1, 1]) && iszero(M[2, 1]) ? [one(Kf), zero(Kf)] : [-M[2, 1], M[1, 1]]
        @assert iszero(x[1] * M[1, 1] + x[2] * M[2, 1]) && iszero(x[1] * M[1, 2] + x[2] * M[2, 2])
        g = vadd(scal(x[1], Nb[1]), scal(x[2], Nb[2]))
        g1 = nz(g[2], "g_1")
        scal(1 // g1, g)
    end
    gw = lefteig(w); gY = lefteig(Yv)
    res = []
    for (label, mus, mud, g, gother) in (("w=b/t simple", w, Yv, gw, gY), ("other eigenvalue simple", Yv, w, gY, gw))
        # opposite scalar identity: v' = D_mus g + s' g on the other eigenline; (D_mud + I) v' = beta' g
        Dg = Dz(g, mus, Kf)
        # solve D_mus g + s' g = lambda gother using two coordinates with nonzero 2x2 minor
        okp = false; sp = zero(Kf)
        for a in 2:7, b in a+1:7
            M2 = matrix(Kf, [g[a] -gother[a]; g[b] -gother[b]])
            if !iszero(det(M2))
                sol = solve(M2, matrix(Kf, 2, 1, [-Dg[a], -Dg[b]]); side = :right)
                sp = sol[1, 1]; okp = true; break
            end
        end
        @assert okp
        vprime = vadd(Dg, scal(sp, g))
        # proper membership: vprime proportional to gother
        prop = all(iszero(vprime[a] * gother[b] - vprime[b] * gother[a]) for a in 2:7 for b in 2:7)
        # twelve joint moments B(a,d)=B(ta,d)=B(Ja,d)=0, a in {f, v}, d in {g, vprime}
        joint = all(iszero(pair(op(a), dd)) for a in (f, v) for dd in (g, vprime) for op in (identity, tmul, Jint))
        lhs2 = vadd(Dz(vprime, mud, Kf), vprime)
        betap = lhs2[2]               # coefficient of t, since g_1 = 1
        scalar_ok = all(iszero, vadd(lhs2, scal(-betap, g)))
        mm = [pair(Jint(g), [k == j ? one(Kf) : zero(Kf) for k in 0:j]) for j in 1:6]
        r, q, X = iibeta(mm, Kf)
        gcdrq = gcd(r, q)
        push!(res, (label, prop, joint, scalar_ok, degree(r), !iszero(coeff(r, 3)), degree(gcdrq), degree(q), r, q))
    end
    return out, res, (d, T, c, w, Yv)
end

Fp = GF(p)
Rp, Dp = polynomial_ring(Fp, :D)
Fmod = Rp([Fp(x) for x in Fco])
println("F mod p: degree ", degree(Fmod), ", squarefree ", isone(gcd(Fmod, derivative(Fmod))))
fac = factor(Fmod)
degs = sort([(degree(g), e) for (g, e) in fac])
println("factor degrees (deg, mult): ", degs)
only = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 10^6
for (phi, e) in sort(collect(fac), by = x -> degree(x[1]))
    degree(phi) > only && continue
    t0 = time()
    if degree(phi) == 1
        Kf = Fp; d = -coeff(phi, 0)
        println("== orbit degree 1: D = ", d)
    else
        Kf, d = finite_field(phi, "d")
        println("== orbit degree ", degree(phi))
    end
    out, res, pt = check_point(Kf, d)
    for (k, v) in sort(collect(out)); println("   ", k, ": ", v); end
    degree(phi) == 1 && println("   (D,T,c,w,Y) = ", pt)
    for (label, prop, joint, scalar_ok, dr, lc3, dg, dq, r, q) in res
        println("   [", label, "] membership of v' in other eigenline: ", prop, "; twelve joint moments: ", joint,
                "; opposite scalar identity: ", scalar_ok, "; deg r = ", dr, " (X^3 coeff nonzero: ", lc3, "); deg q = ", dq,
                "; deg gcd(r,q) = ", dg)
        if degree(phi) == 1
            # deletion control: roots of r alone, q at those roots
            rts = roots(r)
            println("      deletion control: roots of r in F_p: ", rts, "; q at these roots: ", [q(x) for x in rts])
        end
    end
    println("   time ", round(time() - t0, digits = 1), " s"); flush(stdout)
end
println("done")
