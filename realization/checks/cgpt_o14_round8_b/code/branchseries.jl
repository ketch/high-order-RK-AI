# Check B, round 8: exact Laurent series of the source point and of tau along a branch of the moving curve
# (own code). The branch comes from the exact Newton-Puiseux tree (puiseux.jl). Arithmetic: ps.jl (truncated
# Laurent series over the branch's number field with precision tracking; an inversion requires a nonzero
# leading coefficient). Source point: our round-7 formulas (iib7.jl, core.jl).
include(joinpath(@__DIR__, "iib7.jl"))
include(joinpath(@__DIR__, "aberth.jl"))
mono(R, c, v) = PS(v, [i == 1 ? R.base(c) : zero(R.base) for i in 1:R.prec], R)
val(x::PS) = x.v
# k(v), X(v) along a leaf
function branch_kX(lf, base, prec; N = min(lf.S, prec + 24))
    L = lf.L; R = PSRing(L, prec)
    W = leafW(lf, N)
    Wl = psnorm(0, W, R)
    A = one(L); P = 1
    for l in length(lf.path):-1:1
        st = lf.path[l]
        Wl = mono(R, st.be * A^st.n, P * st.n) * (one(R) + Wl)
        A = st.al * A^st.e; P = P * st.e
    end
    kap = mono(R, A, P); xi = Wl
    kst, xst = lf.img
    k = base == "inf" ? inv(kap) : psconst(R, kst) + kap
    X = xst === :inf ? inv(xi) : psconst(R, xst) + xi
    return R, k, X, P, A
end
# polynomial with PS coefficients: value and derivative (Horner)
function phorner(cs, x)
    v = cs[end]; d = zero(x)
    for i in length(cs)-1:-1:1
        d = d * x + v; v = v * x + cs[i]
    end
    v, d
end
# roots in L((v)) of a polynomial with PS coefficients (recursive Newton polygon): at each integer slope the
# edge roots y0 in L; a simple edge root is refined by Newton; a multiple one by the Taylor shift x = y0 v^nu + x1
# and recursion on slopes > nu (roots with non-integer valuations are not in L((v)) and are dropped).
function taylor_shift(cs, x0)
    n = length(cs) - 1
    out = copy(cs)
    for i in 0:n-1, j in n-1:-1:i
        out[j+1] = out[j+1] + x0 * out[j+2]
    end
    out
end
function ps_roots(cs; iters = 14, numin = typemin(Int), depth = 0)
    R = parent(cs[1]); L = R.base
    depth > 12 && error("ps_roots: recursion too deep (multiple root?)")
    vv(x) = isempty(x.c) ? typemax(Int) : x.v
    pts = [(i - 1, vv(cs[i])) for i in 1:length(cs)]
    out = []
    n = length(cs) - 1
    slopes = sort(unique([(pts[j][2] - pts[i][2]) // (i - j) for i in 1:n+1 for j in 1:i-1 if pts[i][2] < typemax(Int) && pts[j][2] < typemax(Int)]))
    for nu in slopes
        denominator(nu) == 1 || continue
        nuI = Int(nu)
        nuI > numin || continue
        w = [pts[i][2] == typemax(Int) ? typemax(Int) : pts[i][2] + (i - 1) * nuI for i in 1:n+1]
        mn = minimum(w)
        idx = [i for i in 1:n+1 if w[i] == mn]
        length(idx) >= 2 || continue
        # the slope must be a genuine edge of the lower hull: all points on or above the line (true by min)
        Ly, y = polynomial_ring(L, "y")
        phi = sum(cs[i].c[1] * y^(i - 1) for i in idx)
        for y0 in roots_in(L, phi)
            iszero(y0) && continue
            mu = 1; dphi = derivative(phi)
            while iszero(evaluate(dphi, y0)); mu += 1; dphi = derivative(dphi); end
            x0 = mono(R, y0, nuI)
            if mu == 1
                x = x0; ok = true
                for it in 1:iters
                    f, df = phorner(cs, x)
                    try
                        x = x - f * inv(df)
                    catch err
                        ok = false; break
                    end
                end
                push!(out, (x, nuI, ok))
            else
                for (x1, nu1, ok1) in ps_roots(taylor_shift(cs, x0); iters = iters, numin = nuI, depth = depth + 1)
                    push!(out, (x0 + x1, nuI, ok1))
                end
            end
        end
    end
    out
end
const MD = moment_data()
# source data along the branch
function branch_source(R, k, X)
    n, La, Lb = iib_moments(k, X)
    ev = typeof(k)[]
    for Dv in 0:3
        M, rhs = rows456(R(Dv), n)
        u = detm3(M); cof = typeof(k)[]
        for col in 1:3
            Mk = copy(M); Mk[:, col] = rhs; push!(cof, detm3(Mk))
        end
        t, sg, bb = cof
        push!(ev, 6 * Dv * t * n[1] + 3 * (Dv * sg - 4 * Dv * u - 4 * t) * n[2] + (20 * u - 4 * sg - bb) * n[3])
    end
    d1 = [ev[2] - ev[1], ev[3] - ev[2], ev[4] - ev[3]]
    inv2 = inv(R(2)); inv3 = inv(R(3))
    d2 = [(d1[2] - d1[1]) * inv2, (d1[3] - d1[2]) * inv2]
    d3 = (d2[2] - d2[1]) * inv3
    Ecub = [ev[1], d1[1] - d2[1] + 2 * d3, d2[1] - 3 * d3, d3]
    found = []
    for (Dv, nuD, okD) in ps_roots(Ecub)
        local T, s, be
        try
            T, s, be, _ = solve_Tsb(Dv, n)
        catch
            continue
        end
        th = (3 * (2 * T * n[1] + (s - 4) * n[2]) + be * n[2] - 2 * Dv * (s - 3) * n[1]) * inv(2 * Dv * T)
        nn = copy(n); nn[0] = th
        P, Q = scale_polys(Dv, T, s, be, nn, MD)
        for (c, nuc, okc) in ps_roots(P)
            qv, _ = phorner(Q, c)
            qscale = minimum((isempty(Q[j].c) ? 10^9 : Q[j].v) + (j - 1) * c.v for j in 1:length(Q))
            if isempty(qv.c) && absprec(qv) >= qscale + 6     # Q(c) = 0 to a meaningful precision
                push!(found, (D = Dv, T = T, s = s, be = be, c = c, n = n, okD = okD, okc = okc, qprec = absprec(qv)))
            end
        end
    end
    found
end

# ---- numerical cross-check along a leaf [N]: evaluate the exact series at t, Newton on C(k, X) = 0 in X
# (exact coefficients), then recover (D, c) numerically by our independent root selection (numfibre's
# source_num, numeric polynomial roots and the common-root test) and tau; orders from |.| at t0 and t0/10.
function numcheck(lf, R, k, X, base, Cint; prec = 1500, t0 = BigFloat(10)^-3)
    CN = AcbField(prec)
    L = lf.L
    rho = degree(L) == 1 ? CN(0) : numroots(polynomial_ring(CN, "z")[1]([CN(coeff(defining_polynomial(L), i)) for i in 0:degree(L)]), CN)[1]
    toC(a) = (p = nfpoly(a); sum(CN(coeff(p, i)) * rho^i for i in 0:degree(p); init = CN(0)))
    evalps(x, t) = sum(toC(x.c[i]) * t^(x.v + i - 1) for i in 1:length(x.c); init = CN(0))
    Rk, _ = polynomial_ring(CN, "kk"); Rx, _ = polynomial_ring(CN, "xx")
    Pj = [Rk([CN(Cint[i, j]) for i in 1:421]) for j in 1:325]
    out = []
    for t in (CN(t0), CN(t0) / 10)
        kk = evalps(k, t); xx = evalps(X, t)
        f = Rx([evaluate(Pj[j], kk) for j in 1:325]); df = derivative(f)
        for it in 1:20
            xx = xx - evaluate(f, xx) / evaluate(df, xx)
            xx = CN(midpoint(real(xx)), midpoint(imag(xx)))
        end
        res = abs(evaluate(f, xx))
        s = source_num_c(kk, xx, CN)
        push!(out, (s, xx, evalps(X, t)))
    end
    lg(z) = log10(BigFloat(midpoint(abs(z))))
    sl(f) = round(Float64(lg(f(out[1][1])) - lg(f(out[2][1]))), digits = 3)
    return (vD = sl(s -> s.D), vT = sl(s -> s.T), vc = sl(s -> s.c), vtau = sl(s -> s.tau),
            dX = Float64(BigFloat(midpoint(abs(out[1][2] - out[1][3]))) / max(BigFloat(midpoint(abs(out[1][2]))), BigFloat(10)^-300)),
            sel = Float64(max(out[1][1].sel, out[2][1].sel)), sel2 = Float64(min(out[1][1].sel2, out[2][1].sel2)))
end
# numeric source point at (k, X) over the acb field CN (same method as numfibre.jl)
function source_num_c(k, X, CS)
    cab(x) = BigFloat(midpoint(abs(x)))
    n, La, Lb = iib_moments(k, X)
    ev = AcbFieldElem[]
    for Dv in 0:3
        M, rhs = rows456(CS(Dv), n)
        u = detm3(M); cof = AcbFieldElem[]
        for col in 1:3
            Mk = copy(M); Mk[:, col] = rhs; push!(cof, detm3(Mk))
        end
        t, sg, bb = cof
        push!(ev, 6 * Dv * t * n[1] + 3 * (Dv * sg - 4 * Dv * u - 4 * t) * n[2] + (20 * u - 4 * sg - bb) * n[3])
    end
    d1 = [ev[2] - ev[1], ev[3] - ev[2], ev[4] - ev[3]]
    d2 = [(d1[2] - d1[1]) // 2, (d1[3] - d1[2]) // 2]
    d3 = (d2[2] - d2[1]) // 3
    a3 = d3; a2 = d2[1] - 3 * d3; a1 = d1[1] - d2[1] + 2 * d3; a0 = ev[1]
    RD, _ = polynomial_ring(CS, "D")
    sp = precision(CS)
    Ds = numroots(RD([a0, a1, a2, a3]), CS)
    best = nothing; bestr = BigFloat(Inf); second = BigFloat(Inf)
    for Dv in Ds
        Dv = CS(midpoint(real(Dv)), midpoint(imag(Dv)))
        T, s, be, _ = solve_Tsb(Dv, n)
        th = (3 * (2 * T * n[1] + (s - 4) * n[2]) + be * n[2] - 2 * Dv * (s - 3) * n[1]) * inv(2 * Dv * T)
        nn = copy(n); nn[0] = th
        P, Q = scale_polys(Dv, T, s, be, nn, MD)
        RC, _ = polynomial_ring(CS, "c")
        cs = numroots(RC(P), CS)
        for c in cs
            c = CS(midpoint(real(c)), midpoint(imag(c)))
            num = cab(sum(Q[j] * c^(j - 1) for j in 1:8))
            den = sum(cab(Q[j]) * cab(c)^(j - 1) for j in 1:8)
            rr = num / den
            if rr < bestr
                second = bestr; bestr = rr; best = (Dv, T, s, be, c)
            elseif rr < second
                second = rr
            end
        end
    end
    Dv, T, s, be, c = best
    spt = source_point(k, X, Dv, T, s, be, c, MD)
    return (D = Dv, T = T, s = s, be = be, c = c, tau = spt.op.tau, sel = bestr, sel2 = second)
end
isunit_try(x::AcbFieldElem) = !contains_zero(x)

# ---- tau over Laurent series with smallest-order pivoting (same definitions as core.jl `opposite`) ----
# Kernel of the four rows (f, u, Jf, Ju) paired with t^1..t^6: complete pivoting by least valuation picks
# four pivot columns; the other two are free (identity there). H, T0 on the kernel; L = T0 H^{-1};
# S g = t g' - (L g)' + (L g)'(0) K' in the kernel basis, plus the identity; tau = det(tr(LS) I - tr(S) L).
function tau_ps(f, u)
    R = parent(f[1])
    rows = [f, u, pJ(f), pJ(u)]
    A = [Bmono(rows[r], kk) for r in 1:4, kk in 1:6]
    vv(x) = isempty(x.c) ? typemax(Int) : x.v
    # complete pivoting on a working copy to choose the pivot columns
    W = copy(A); rowsleft = collect(1:4); colsleft = collect(1:6); pc = Int[]
    for step in 1:4
        best = (typemax(Int), 0, 0)
        for r in rowsleft, c in colsleft
            vv(W[r, c]) < best[1] && (best = (vv(W[r, c]), r, c))
        end
        best[1] == typemax(Int) && error("four-row rank below 4 to precision")
        _, r0, c0 = best
        ip = inv(W[r0, c0])
        for r in rowsleft
            r == r0 && continue
            fct = W[r, c0] * ip
            for c in colsleft
                W[r, c] -= fct * W[r0, c]
            end
        end
        push!(pc, c0); filter!(!=(r0), rowsleft); filter!(!=(c0), colsleft)
    end
    fr = sort(colsleft); pc = sort(pc)
    # solve A[:, pc] X = -A[:, fr] by Gauss-Jordan with least-valuation partial pivoting
    M = A[:, pc]; B = -A[:, fr]
    for kcol in 1:4
        piv = argmin([i >= kcol ? vv(M[i, kcol]) : typemax(Int) for i in 1:4])
        vv(M[piv, kcol]) == typemax(Int) && error("singular pivot block")
        if piv != kcol
            M[kcol, :], M[piv, :] = M[piv, :], M[kcol, :]
            B[kcol, :], B[piv, :] = B[piv, :], B[kcol, :]
        end
        ip = inv(M[kcol, kcol])
        for i in 1:4
            i == kcol && continue
            fct = M[i, kcol] * ip
            for j in kcol:4; M[i, j] -= fct * M[kcol, j]; end
            for j in 1:2; B[i, j] -= fct * B[kcol, j]; end
        end
    end
    Xs = [B[i, j] * inv(M[i, i]) for i in 1:4, j in 1:2]
    g = Vector{Vector{typeof(f[1])}}(undef, 2)
    for e in 1:2
        v = zpoly(R)
        for (ii, kk) in enumerate(pc); v[kk+1] = Xs[ii, e]; end
        v[fr[e]+1] = one(R)
        g[e] = v
    end
    kap = inv(R(56)); src = [f, u]
    Hm = Matrix{typeof(f[1])}(undef, 2, 2); Tm = similar(Hm)
    for i in 1:2, kk in 1:2
        dv = pderiv(g[i])
        Hm[i, kk] = Bpair(dv, src[kk]) - kap * dv[1] * src[kk][2]
        Tm[i, kk] = Bpair(tmul(dv), src[kk])
    end
    dH = Hm[1, 1] * Hm[2, 2] - Hm[1, 2] * Hm[2, 1]
    idH = inv(dH)
    Hi = [Hm[2, 2]*idH -Hm[1, 2]*idH; -Hm[2, 1]*idH Hm[1, 1]*idH]
    L = Tm * Hi
    Sig = Matrix{typeof(f[1])}(undef, 2, 2)
    for i in 1:2
        Lg = padd(pscal(L[i, 1], g[1]), pscal(L[i, 2], g[2]))
        dLg = pderiv(Lg)
        Sg = psub(tmul(pderiv(g[i])), dLg)
        for kk in 0:6; Sg[kk+1] += dLg[1] * R(KPC[kk+1]); end
        Sig[i, 1] = Sg[fr[1]+1]; Sig[i, 2] = Sg[fr[2]+1]
        # membership: the residual Sg - Sig g must vanish to its precision
        res = psub(Sg, padd(pscal(Sig[i, 1], g[1]), pscal(Sig[i, 2], g[2])))
        all(x -> isempty(x.c), res) || error("plane membership fails to precision")
        Sig[i, i] += one(R)
    end
    tt = Sig[1, 1] + Sig[2, 2]; LS = L * Sig
    bb = LS[1, 1] + LS[2, 2]; trL = L[1, 1] + L[2, 2]; detL = L[1, 1] * L[2, 2] - L[1, 2] * L[2, 1]
    tau = bb^2 - bb * tt * trL + tt^2 * detL
    return tau, dH
end

# numerical roots: Arb's validated root finder, falling back to our Aberth iteration
function numroots(f, CC)
    sp = precision(CC)
    try
        return roots(f; target = sp ÷ 4, initial_prec = sp, max_prec = 8 * sp)
    catch
        return aberth(f, CC; maxit = 3000, tol = BigFloat(2)^(-(sp ÷ 8)), strict = false)[1]
    end
end
