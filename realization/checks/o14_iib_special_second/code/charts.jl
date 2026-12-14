# Normalized moment charts af, onef, bXf, r0f, r1f, xxf, xxi, kif, kxf, kxi (README of round 10), verified with
# our own equations.  Exact part (over Q or Q(k*)): substitute the chart (k, X) = (k(t,y), X(t,y)) into the moments,
# E3, n6, u, Delta and compute exact t-adic orders and leading coefficients (polynomials in y, D, ...).  Modular part
# (Hensel): on the residue algebra of each support (candidate data from centres.json) the six rows with the moments
# divided by t^m vanish at t = 0, the 6x6 Jacobian in (y, D or W, T, s, b, c) is a unit (one smooth germ with
# parameter t per root, by the implicit function theorem over the unramified extension of Z_p), T and c are units,
# and the leading coefficients that make the listed orders exact are units.
include("base.jl")
include("modalg.jl")

const centres = read_centres(ARGS[1])

struct Chart
    name::String
    K::Any          # coefficient field (QQ or number field)
    kfin::Bool      # k = k0 + t (true) or k = y / k = 1/t
    spec::Symbol
    inf::Bool       # D infinite (W chart)
end

# chart substitution: returns, for f in QR, a polynomial F in CR = K[t,y,D,T,s,b,c] and an integer sh with
# f(k(t,y), X(t,y), ...) = t^sh * F
function make_ring(K)
    polynomial_ring(K, ["t", "y", "D", "T", "s", "b", "c"])
end

function subst(f, spec, CR, kstar)
    t, y, Dd, Tt, Ss, Bb, Cc = gens(CR)
    K = base_ring(CR)
    # (kn, kd, Xn, Xd) with k = kn / t^kd, X = Xn / t^Xd
    if spec == :af
        kn, kd, Xn, Xd = K(QQ(5, 6)) + t, 0, QQ(3, 5) * t + t^2 * y, 0
    elseif spec == :onef
        kn, kd, Xn, Xd = 1 + t, 0, -t + t^2 * y, 0
    elseif spec == :bXf
        kn, kd, Xn, Xd = K(QQ(3, 2)) + t, 0, 2 + t * y, 0
    elseif spec == :rf
        kn, kd, Xn, Xd = kstar + t, 0, 5 - 3 * kstar + t * y, 0
    elseif spec == :xx
        kn, kd, Xn, Xd = y, 0, one(CR), 1
    elseif spec == :ki
        kn, kd, Xn, Xd = one(CR), 1, y, 0
    elseif spec == :kx
        kn, kd, Xn, Xd = one(CR), 1, y, 1
    end
    dk = degree(f, VK); dX = degree(f, VX)
    acc = zero(CR)
    for (cf, ex) in zip(coefficients(f), exponent_vectors(f))
        a, bx = ex[1], ex[2]
        term = K(cf) * kn^a * Xn^bx * t^(kd * (dk - a) + Xd * (dX - bx))
        term *= Dd^ex[3] * Tt^ex[4] * Ss^ex[5] * Bb^ex[6] * Cc^ex[7]
        acc += term
    end
    sh = -(kd * dk + Xd * dX)
    acc, sh
end

# t-adic valuation and leading coefficient (as polynomial with t = 0) of F in CR
function tval(F, CR)
    iszero(F) && return (typemax(Int), F)
    v = minimum(ex[1] for ex in exponent_vectors(F))
    t = gen(CR, 1)
    lc = zero(CR)
    for (cf, ex) in zip(coefficients(F), exponent_vectors(F))
        if ex[1] == v
            e2 = copy(ex); e2[1] = 0
            lc += cf * prod(gen(CR, i)^e2[i] for i in 1:7)
        end
    end
    v, lc
end

# W chart for D infinite: f(D) of degree d in D equals D^d * g(W) with g = sum f_i W^{d-i}; returns (g, -d)
function wchart(F, CR)
    d = degree(F, 3)
    Dd = gen(CR, 3)
    g = sum(coeff(F, [3], [i]) * Dd^(d - i) for i in 0:d)
    g, -d
end

function run_chart(name, spec, inf; Knf = QQ, kstar = nothing, kroot_mod = nothing)
    CR, gs = make_ring(Knf)
    t, y, Dd, Tt, Ss, Bb, Cc = gs
    out = String[]
    # ---------- exact part ----------
    ns = [subst(NU[j], spec, CR, kstar) for j in 1:6]
    vals_n = [tval(F, CR)[1] + sh for (F, sh) in ns]
    m = minimum(vals_n)
    lcn = [tval(F, CR)[1] + sh == m ? tval(F, CR)[2] : zero(CR) for (F, sh) in ns]
    # normalized moments n_j / t^m as polynomials in t
    ntil = [begin
        F, sh = ns[j]
        e = sh - m                      # n_j/t^m = t^e * F, e may be negative only if F divisible
        if e >= 0
            F * t^e
        else
            q, r = divrem(F, t^(-e)); @assert iszero(r); q
        end
    end for j in 1:6]
    E3s = subst(E3, spec, CR, kstar); n6s = ns[6]; Ds = subst(Delta, spec, CR, kstar)
    us = subst(CC.u, spec, CR, kstar)
    vE3, lE3 = tval(E3s[1], CR); vE3 += E3s[2]
    vD, lD = tval(Ds[1], CR); vD += Ds[2]
    vn6 = vals_n[6]
    # u: finite D: valuation as polynomial in (y, D); infinite D: u = D^2 * g(W)
    if inf
        g, shw = wchart(us[1], CR)
        vu, lu = tval(g, CR); vu += us[2] + shw   # lower bound (W has positive order)
    else
        vu, lu = tval(us[1], CR); vu += us[2]
    end
    vX = spec in (:af, :onef) ? 1 : spec in (:xx, :kx) ? -1 : 0
    vk = spec in (:ki, :kx) ? -1 : 0
    push!(out, "$name exact: orders of n_j $(vals_n), m = $m; v(E3) >= $vE3, v(n6) >= $vn6, v(Delta) >= $vD, v(u) >= $vu, v(X) = $vX, v(k) = $vk")
    # ---------- rows with normalized moments ----------
    n0 = sum(Knf(theta[j]) * Cc^j * ntil[j] for j in 1:6)
    # rows in (D, T, s, b, c) with moments ntil; use base.jl's row structure through a generic rebuild
    function rowsN(Dv, Tv, sv, bv, cv)
        nn(i) = i == 0 ? n0 : ntil[i]
        f1 = sum(Knf(w_f1[i]) * Cc^i * ntil[i] for i in 1:6)
        J1 = sum(Knf(w_J1[i]) * Cc^i * ntil[i] for i in 1:6)
        rs = [Dv * (Cc * Tv * J1 + (sv - 2) * n0 + (1 - Cc * Tv) * f1 * Knf(QQ(1, 56))) - 2Tv * n0 - (2 * (sv - 3) + bv) * ntil[1]]
        for j in 2:6
            push!(rs, j * (j - 1) * Dv * Tv * nn(j - 2) + j * (Dv * sv - (j + 1) * (Dv + Tv)) * nn(j - 1) +
                      ((j + 1) * (j + 2 - sv) - bv) * nn(j))
        end
        rs
    end
    if inf
        # D = 1/W, b = b'/W, rows times W: rows are linear in D and b
        RW = rowsN(Dd, Tt, Ss, Bb, Cc)   # here Dd plays D; convert
        R = typeof(t)[]
        for r in RW
            A1 = coeff(r, [3], [1]); A0b = coeff(r, [3], [0])
            A2 = coeff(A0b, [6], [1]); A0 = coeff(A0b, [6], [0])
            @assert degree(r, 3) <= 1 && iszero(coeff(A1, [6], [1]))
            push!(R, A1 + Bb * A2 + Dd * A0)
        end
    else
        R = rowsN(Dd, Tt, Ss, Bb, Cc)
    end
    # ---------- modular part ----------
    arr = centres[name]
    h = polyFromAsc(arr[1]); G = Alg(h); N = degree(h)
    dat = [el(G, polyFromAsc(a)) for a in arr[2:end]]
    @assert lift(dat[1]) == yv
    # coefficient map K -> A
    if Knf == QQ
        cmapA = x -> G.A(qq2Fp(QQ(x)))
    else
        a0 = Fp(kroot_mod)
        cmapA = x -> begin
            pol = Nemo.Generic.Poly   # unused
            acc = zero(G.A)
            xv = x
            for i in 0:degree(Knf)-1
                acc += G.A(qq2Fp(coeff(xv, i))) * G.A(a0)^i
            end
            acc
        end
    end
    evC(F, vv) = begin
        accv = zero(G.A)
        for (cf, ex) in zip(coefficients(F), exponent_vectors(F))
            tm = cmapA(cf)
            for i in 1:7
                ex[i] > 0 && (tm *= vv[i]^ex[i])
            end
            accv += tm
        end
        accv
    end
    Z = zero(G.A)
    vv = [Z, dat[1], dat[2], dat[3], dat[4], dat[5], dat[6]]    # t = 0, y, D(or W), T, s, b, c
    rvals = [evC(r, vv) for r in R]
    if !all(iszeroA(G, x) for x in rvals) && inf
        # b slot holds b' in the W chart: solve from row 3 (linear in b')
        a1 = evC(coeff(R[3], [6], [1]), vv); a0v = evC(coeff(R[3], [6], [0]), vv)
        @assert isunitA(G, a1)
        vv[6] = -a0v * inv(a1)
        rvals = [evC(r, vv) for r in R]
        push!(out, "   (b' recomputed from row 3)")
    end
    @assert all(iszeroA(G, x) for x in rvals) "$name rows do not vanish"
    vars6 = [2, 3, 4, 5, 6, 7]
    J = [evC(derivative(r, v), vv) for r in R, v in vars6]
    @assert isunitA(G, detA(G, J)) "$name 6x6 Jacobian"
    # tangent: d/dt of (y, D/W, T, s, b, c) = -J^{-1} dR/dt
    rt = [-evC(derivative(r, 1), vv) for r in R]
    tang = solveA(G, J, rt)
    @assert isunitA(G, vv[4]) && isunitA(G, vv[7]) "$name T, c units"
    if inf
        @assert iszeroA(G, vv[3]) "W = 0"
        @assert isunitA(G, tang[2]) "$name dW/dt unit (v(1/D) = 1)"
    else
        @assert isunitA(G, vv[3]) "$name D unit"
    end
    # exactness of m, E3, n6, Delta orders: leading coefficients units at the centre
    m_exact = any(!iszero(lcn[j]) && isunitA(G, evC(lcn[j], vv)) for j in 1:6)
    ex_E3 = isunitA(G, evC(lE3, vv)); ex_D = isunitA(G, evC(lD, vv))
    ex_n6 = vals_n[6] == m ? isunitA(G, evC(lcn[6], vv)) : :not_min
    ex_u = isunitA(G, evC(lu, vv))
    @assert m_exact
    @assert ex_D "Delta order must be exact"
    # guards: y unit where k or X depend on y and must be nonzero
    yunit = isunitA(G, vv[2])
    b = 6m + (inf ? 2 : 0)
    push!(out, "$name modular: $N simple places (germ parameter t); m exact $m_exact; E3 order exact $ex_E3; n6 order exact $ex_n6; Delta order exact $ex_D; u lower bound attained $ex_u; y unit $yunit; v(D) = $(inf ? -1 : 0); b = 6m$(inf ? "+2" : "") = $b")
    ords = (X = vX, E3 = vE3, n6 = vn6, D = inf ? -1 : 0, u = vu, T = 0, c = 0, Delta = vD)
    return N, ords, b, out
end

function main()
    results = []
    for (name, spec, inf) in (("af", :af, false), ("onef", :onef, false), ("bXf", :bXf, false),
        ("xxf", :xx, false), ("xxi", :xx, true), ("kif", :ki, false), ("kxf", :kx, false), ("kxi", :kx, true))
        t0 = time()
        N, ords, b, out = run_chart(name, spec, inf)
        foreach(println, out); println("   time $(round(time()-t0,digits=1)) s"); flush(stdout)
        push!(results, (name, N, ords, b))
    end
    # r0f, r1f over Q(k*), 9k*^2 - 23k* + 15 = 0
    Qx, xq = polynomial_ring(QQ, "x")
    Knf, a = number_field(9xq^2 - 23xq + 15, "a")
    # roots modulo p
    Fz, zz = polynomial_ring(Fp, "z")
    rts = [-coeff(f, 0) * inv(coeff(f, 1)) for (f, _) in factor(Fz([Fp(15), Fp(-23), Fp(9)]))]
    @assert length(rts) == 2
    for name in ("r0f", "r1f")
        okd = false
        for r in rts
            try
                t0 = time()
                N, ords, b, out = run_chart(name, :rf, false; Knf = Knf, kstar = a, kroot_mod = lift(r))
                foreach(println, out); println("   k* = $(r) mod p; time $(round(time()-t0,digits=1)) s")
                push!(results, (name, N, ords, b)); okd = true
                break
            catch e
                println("   $name with k* = $r mod p: ", sprint(showerror, e)[1:min(end, 120)])
            end
        end
        @assert okd
    end
    println("\nSUMMARY name N orders(X E3 n6 D u T c Delta) b")
    for (name, N, o, b) in results
        println("$name $N  $(o.X) $(o.E3) $(o.n6) $(o.D) $(o.u) $(o.T) $(o.c) $(o.Delta)  $b")
    end
end
main()
