# Check B, round 10 (own code): exact Newton-Puiseux branches of the moving curve C(k, X) at a chosen point
# (base k* = root of an irreducible polynomial over Q, or infinity; X* in Q(k*) or infinity), and along each
# branch the orders of X, E3, n6, D, u, T, c, s, beta, delta, of the round-10 determinant
#   h = det[U, M, lU, lM, HU, HM],  U_j = c^(j-1) n_j,  M_j = j c T U_(j-1) - j U_j,  U_0 = A.U,  M_0 = A.M,
#   (lV)_j = j V_(j-1),  (HV)_1 = G.V,  (HV)_j = j (j-1) V_(j-2),
# (n_j = our primitive moments, equal to ChatGPT's iib n_j up to one rational constant, polycmp.jl), and of the
# reflected trace tau (our round-5..8 definition, tau_ps in branchseries.jl, from the stage functions f, u).
# Tree and series code: check B of round 8 (puiseux.jl, branchseries.jl, ps.jl), unchanged.
#
# o14_iib_uorders (2026-12-14): branch10.jl of cgpt_o14_round10_b with three additions, marked "uorders":
#   REQU=1    a precision counts as sufficient only if u is determined too (round 10_b stopped once h and tau were);
#   ALLPREC=1 run every precision in SERIES (to compare the results at two precisions);
#   a "UDETAIL" line per precision: order, absolute precision and leading coefficient of u (exact, in the leaf
#   field), the same for the Cramer numerators t, sg, bb, and the checks t - T u, sg - s u, bb - beta u = 0 to
#   their precision (T, s, beta come from solve_Tsb, a computation separate from the polynomial u).
# usage: branch10.jl NAME BASE XSTAR S [ONLY]
#   BASE  = "inf" or ascending integer coefficients "c0,c1,..." of an irreducible polynomial in k
#   XSTAR = "inf" or "p0,p1,..." ascending rational coefficients of X* as a polynomial in the base root a
#   S     = precision of the initial table in the base parameter
#   ONLY  = optional ";"-separated list of leaf strings to expand in the series stage
# ENV: PRUNEDEG, SCAP (tree), SERIES (relative precisions, e.g. "20,40"), MAXDEG (largest leaf field for series)
include(joinpath(@__DIR__, "loadC.jl"))
include(joinpath(@__DIR__, "puiseux.jl"))
include(joinpath(@__DIR__, "branchseries.jl"))     # iib7.jl (core.jl, ps.jl, ...), branch_kX, branch_source, tau_ps
include(joinpath(@__DIR__, "setup10.jl"))          # our polynomial ring RR = Q[k, X, D, c] and build()

name = ARGS[1]; basespec = ARGS[2]; xspec = ARGS[3]; S = parse(Int, ARGS[4])
only = length(ARGS) >= 5 ? ARGS[5] : ""
Cint = loadC()
cols = [Qx([QQ(Cint[i, j]) for i in 1:421]) for j in 1:325]
isinf = basespec == "inf"
if isinf
    K0 = qfield(); a0 = K0(0); basepoly = nothing
else
    cf = [parse(Int, x) for x in split(basespec, ",")]
    basepoly = Qx(cf)
    if length(cf) == 2
        K0 = qfield(); a0 = K0(-QQ(cf[1], cf[2]))
    else
        K0, a0 = number_field(basepoly, "a")
    end
end
xstar = xspec == "inf" ? :inf : sum(QQ(parse(BigInt, split(x, "/")[1]), length(split(x, "/")) == 2 ? parse(BigInt, split(x, "/")[2]) : 1) * a0^(i - 1) for (i, x) in enumerate(split(xspec, ",")))
println("[$name] base ", isinf ? "infinity" : string(basepoly), "  (base field degree $(degree(K0)))  X* = $xstar  S = $S")
function kexp(p)
    if isinf
        return [K0(coeff(p, 420 - l)) for l in 0:S-1]
    elseif degree(K0) == 1
        sh = p(Qx([coeff(a0, 0), QQ(1)]))
        return [K0(coeff(sh, l)) for l in 0:S-1]
    else
        out = typeof(a0)[]; d = p
        for l in 0:S-1
            push!(out, evaluate(d, a0)); d = derivative(d) * QQ(1, l + 1)
        end
        return out
    end
end
KE = [kexp(cols[j]) for j in 1:325]
Ky, Y = polynomial_ring(K0, "Y")
fib = sum(KE[j][1] * Y^(j - 1) for j in 1:325)
println("fibre degree ", degree(fib), " (sheets at X = infinity: ", 324 - degree(fib), ")")
function mult_at(f, a)
    m = 0
    while true
        qq, r = divrem(f, Y - a)
        iszero(r) || return m
        f = qq; m += 1
    end
end
mu = xstar === :inf ? 324 - degree(fib) : mult_at(fib, xstar)
println("multiplicity of X* in the fibre: $mu")
mu >= 1 || error("X* is not on the fibre")
# local table (copied logic of check B round 8 exactfib.jl, table_at)
function table_at(L, emb, z)
    G = [zero(L) for _ in 1:S, _ in 1:325]
    for l in 0:S-1
        if degree(K0) == 1 && (z === :inf || degree(L) == 1)
            row = Qx([coeff(KE[j][l+1], 0) for j in 1:325])
            if z === :inf
                for j in 0:324; G[l+1, j+1] = L(coeff(row, 324 - j)); end
            else
                sh = row(Qx([coeff(z, 0), QQ(1)]))
                for j in 0:324; G[l+1, j+1] = L(coeff(sh, j)); end
            end
        else
            d = degree(L); vals = [emb(KE[j][l+1]) for j in 1:325]
            if z === :inf
                for j in 0:324; G[l+1, j+1] = vals[325-j]; end
            else
                comps = [Qx([coeff(vals[j], m) for j in 1:325]) for m in 0:d-1]
                acc = [zero(L) for _ in 1:325]
                gL = gen(L); zp = one(L); der = copy(comps)
                for ll in 0:324
                    all(iszero, der) && break
                    for m in 0:d-1
                        iszero(der[m+1]) && continue
                        cm = zp * gL^m
                        for j in 0:degree(der[m+1])
                            c = coeff(der[m+1], j)
                            iszero(c) || (acc[j+1] += c * cm)
                        end
                    end
                    der = [derivative(p) * QQ(1, ll + 1) for p in der]
                    zp *= z
                end
                for j in 0:324; G[l+1, j+1] = acc[j+1]; end
            end
        end
    end
    G
end
t0 = time()
G = table_at(K0, identity, xstar)
nd = Node(K0, G, S, Step[], "", [a0, xstar])
empty!(PRUNED)
leaves = expand(nd)
tot = sum(p[2] for p in PRUNED; init = 0) ÷ degree(K0)
for lf in leaves
    E = prod(s.e for s in lf.path; init = 1)
    global tot += E * (degree(lf.L) ÷ degree(K0))
    println("  leaf:", lf.desc, "  e=$E  absdeg=$(degree(lf.L))  S=$(lf.S)")
end
println("  sheets accounted (per base root): $tot of $mu; tree time ", round(time() - t0, digits = 1), " s"); flush(stdout)

# ---- our polynomials ----
B = build()
coefD(p, i) = (q = zero(RR); for (cf, ex) in zip(coefficients(p), exponent_vectors(p)); ex[3] == i && (q += cf * kk^ex[1] * XX^ex[2]); end; q)
E3poly = divexact(coefD(B.E, 3), B.gE)     # B.E still carries its D-content gE = k X delta / 6 (polycmp.jl)
npoly = B.n
upoly = B.u
deltapoly = kk * (6 * XX^2 - 15 * XX + 10) - 4 * XX^3 + 9 * XX^2 - 5 * XX
function evalp(p, k, X, Dv)
    R = parent(k); acc = zero(R)
    kp = Dict{Int,Any}(0 => one(R)); xp = Dict{Int,Any}(0 => one(R)); dp = Dict{Int,Any}(0 => one(R))
    pw(d, x, e) = get!(d, e) do; x^e; end
    for (cf, ex) in zip(coefficients(p), exponent_vectors(p))
        ex[4] == 0 || error("c in polynomial")
        acc += psconst(R, cf) * pw(kp, k, ex[1]) * pw(xp, X, ex[2]) * pw(dp, Dv, ex[3])
    end
    acc
end
const A6 = [54, -675, 3300, -7425, 7722, -3003]
const G6 = [54 * A6[j] + (j + 1) * (j < 6 ? A6[j+1] : 0) for j in 1:6]
vv(x) = isempty(x.c) ? typemax(Int) : x.v
function psdet(Min)
    M = copy(Min); n = size(M, 1); d = one(M[1, 1]); sgn = 1
    for col in 1:n
        best = (typemax(Int), 0, 0)
        for r in col:n, c in col:n
            vv(M[r, c]) < best[1] && (best = (vv(M[r, c]), r, c))
        end
        best[1] == typemax(Int) && return nothing      # singular to the available precision
        _, r0, c0 = best
        if r0 != col; M[col, :], M[r0, :] = M[r0, :], M[col, :]; sgn = -sgn; end
        if c0 != col; M[:, col], M[:, c0] = M[:, c0], M[:, col]; sgn = -sgn; end
        p = M[col, col]; d = d * p; ip = inv(p)
        for r in col+1:n
            f = M[r, col] * ip
            for c in col+1:n
                M[r, c] = M[r, c] - f * M[col, c]
            end
        end
    end
    sgn == 1 ? d : -d
end
function hdet(n, c, T)
    R = parent(c)
    U = [c^(j - 1) * n[j] for j in 1:6]
    U0 = sum(A6[j] * U[j] for j in 1:6)
    M = [j * c * T * (j == 1 ? U0 : U[j-1]) - j * U[j] for j in 1:6]
    M0 = sum(A6[j] * M[j] for j in 1:6)
    ell(V, V0) = [j * (j == 1 ? V0 : V[j-1]) for j in 1:6]
    Hop(V, V0) = [j == 1 ? sum(G6[i] * V[i] for i in 1:6) : (j == 2 ? 2 * V0 : j * (j - 1) * V[j-2]) for j in 1:6]
    rows = [U, M, ell(U, U0), ell(M, M0), Hop(U, U0), Hop(M, M0)]
    Mx = [rows[r][j] for r in 1:6, j in 1:6]
    psdet(Mx)
end
lv(x) = x === nothing ? "undet" : (isempty(x.c) ? ">=$(absprec(x))" : string(x.v))

if get(ENV, "SERIES", "0") != "0"
    PRECS = [parse(Int, x) for x in split(ENV["SERIES"], ",")]
    maxdeg = parse(Int, get(ENV, "MAXDEG", "16"))
    for lf in leaves
        E = prod(s.e for s in lf.path; init = 1)
        if only != "" && !(strip(lf.desc) in strip.(split(only, ";")))
            continue
        end
        if degree(lf.L) > maxdeg
            println("RESULT [$name] leaf:", lf.desc, " | e=$E absdeg=$(degree(lf.L)) | skipped (field degree)"); flush(stdout); continue
        end
        done = false
        for prec in PRECS
            t1 = time()
            local R, k, X, found
            try
                R, k, X, P, Aa = branch_kX(lf, isinf ? "inf" : "fin", prec)
                found = branch_source(R, k, X)
            catch err
                println("  leaf ", lf.desc, ": failed at precision $prec: ", sprint(showerror, err)); continue
            end
            if length(found) != 1
                println("  leaf ", lf.desc, ": ", length(found), " source solutions at precision $prec"); continue
            end
            f = found[1]
            local tau, h, nprim, E3v, uv, dl, Eok, sp   # uorders: sp added
            try
                nprim = [evalp(npoly[j], k, X, one(R)) for j in 1:6]
                E3v = evalp(E3poly, k, X, one(R))
                uv = evalp(upoly, k, X, f.D)
                dl = evalp(deltapoly, k, X, one(R))
                h = hdet(nprim, f.c, f.T)
                sp = source_point(k, X, f.D, f.T, f.s, f.be, f.c, MD; want_op = false)
                Eok = all(x -> isempty(x.c), sp.E)
                tau, _ = tau_ps(sp.f, sp.u)
            catch err
                println("  leaf ", lf.desc, ": evaluation failed at precision $prec: ", sprint(showerror, err)); continue
            end
            ok = Eok && h !== nothing && !isempty(h.c) && !isempty(tau.c)
            # uorders: details of u and consistency with T, s, beta
            get(ENV, "REQU", "0") == "1" && (ok = ok && !isempty(uv.c))
            try
                tv = evalp(B.t, k, X, f.D); sgv = evalp(B.sg, k, X, f.D); bbv = evalp(B.bb, k, X, f.D)
                rT = tv - f.T * uv; rs = sgv - f.s * uv; rb = bbv - f.be * uv
                lead(x) = isempty(x.c) ? "none" : string(x.c[1])
                println("UDETAIL [$name] leaf:", lf.desc, " | prec $prec | u: v ", lv(uv), " absprec ", absprec(uv),
                        " lead ", lead(uv), " | t: v ", lv(tv), " absprec ", absprec(tv), " | sg: v ", lv(sgv), " | bb: v ", lv(bbv),
                        " | t-Tu, sg-su, bb-beta*u zero to absprec: ", join([(isempty(x.c) ? string(absprec(x)) : "NONZERO v=$(x.v)") for x in (rT, rs, rb)], ", "),
                        " | identity E zero to absprec: ", minimum(absprec(x) for x in sp.E))
            catch err
                println("  leaf ", lf.desc, ": UDETAIL failed at precision $prec: ", sprint(showerror, err))
            end
            # uorders: certified u. D comes from Newton iterations (ps_roots); certify how far it agrees with a true
            # root D* of the node cubic f(D) = B.E(k, X, D) by the Newton polygon of g(y) = f(D + y) = sum g_j y^j:
            # if v(g_0) >= A0, v(g_1) = w and v(g_j) + (j-1)(A0 - w) > w for j = 2, 3, then exactly one root y* has
            # v(y*) >= d0 = A0 - w, so D* = D + O(v^d0). Then u is evaluated at D truncated to absolute precision d0
            # (tracked arithmetic), which gives u(k, X, D*) correctly to the reported absolute precision.
            try
                Ec = [evalp(coefD(B.E, i), k, X, one(R)) for i in 0:3]
                g = [sum(binomial(i, j) * Ec[i+1] * f.D^(i - j) for i in j:3) for j in 0:3]
                lowv(x) = isempty(x.c) ? absprec(x) : x.v      # a lower bound for the order
                A0 = lowv(g[1])
                isempty(g[2].c) && error("g_1 undetermined")
                w = g[2].v; d0 = A0 - w
                hens = all(lowv(g[j+1]) + (j - 1) * d0 > w for j in 2:3)
                Dc = trunc_abs(f.D, d0)
                uc = evalp(upoly, k, X, Dc)
                same = !isempty(uc.c) && !isempty(uv.c) && uc.v == uv.v && uc.c[1] == uv.c[1]
                println("UCERT [$name] leaf:", lf.desc, " | prec $prec | v(g0) >= $A0, v(g1) = $w, v(g2) >= $(lowv(g[3])), v(g3) >= $(lowv(g[4])) | Hensel condition $hens | D* = D + O(v^$d0), v(D) ",
                        lv(f.D), " absprec(D) ", absprec(f.D), " | u(D*): v ", lv(uc), " absprec ", absprec(uc),
                        " lead ", isempty(uc.c) ? "none" : string(uc.c[1]), " | same order and leading coefficient as u(D): $same")
            catch err
                println("  leaf ", lf.desc, ": UCERT failed at precision $prec: ", sprint(showerror, err))
            end
            flush(stdout)
            println("RESULT [$name] leaf:", lf.desc, " | e=$E absdeg=$(degree(lf.L)) | prec $prec | vals X E3 n6 D u T c s beta delta: ",
                    join([lv(X), lv(E3v), lv(nprim[6]), lv(f.D), lv(uv), lv(f.T), lv(f.c), lv(f.s), lv(f.be), lv(dl)], " "),
                    " | v(h) ", lv(h), " | v(tau) ", lv(tau), " | identity ok $Eok | ", round(time() - t1, digits = 1), " s")
            flush(stdout)
            ok && (done = true; get(ENV, "ALLPREC", "0") == "1" || break)
        end
        done || println("RESULT [$name] leaf:", lf.desc, " | e=$E absdeg=$(degree(lf.L)) | NOT DETERMINED at precisions $PRECS")
    end
end
println("[$name] finished, total time ", round(time() - t0, digits = 1), " s")
