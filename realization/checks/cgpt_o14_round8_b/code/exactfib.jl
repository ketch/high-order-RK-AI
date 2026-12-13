# Check B, round 8: exact fibre of C over a base point and Newton-Puiseux trees at its multiple points (own code).
# usage: exactfib.jl BASE S [XSTAR]   BASE in 0, 1, 2, inf, q;  S = initial precision in the base parameter kappa.
include(joinpath(@__DIR__, "loadC.jl"))
include(joinpath(@__DIR__, "puiseux.jl"))
Cint = loadC()
base = ARGS[1]; S = parse(Int, ARGS[2]); only = length(ARGS) >= 3 ? ARGS[3] : ""
cols = [Qx([QQ(Cint[i, j]) for i in 1:421]) for j in 1:325]       # column j: polynomial in k
K0 = base == "q" ? number_field(Qx([10, -15, 6]), "a")[1] : qfield()
a0 = base == "q" ? gen(K0) : K0(base == "inf" ? 0 : parse(Int, base))
println("base $base, S = $S, base field degree $(degree(K0))")
# kappa-expansion of the columns: coefficient of kappa^l, l < S, as elements of K0
function kexp(p)
    if base == "inf"
        return [K0(coeff(p, 420 - l)) for l in 0:S-1]
    elseif base == "q"
        out = typeof(a0)[]; d = p
        for l in 0:S-1
            push!(out, evaluate(d, a0)); d = derivative(d) * QQ(1, l + 1)
        end
        return out
    else
        sh = p(Qx([QQ(parse(Int, base)), QQ(1)]))
        return [K0(coeff(sh, l)) for l in 0:S-1]
    end
end
KE = [kexp(cols[j]) for j in 1:325]               # KE[j][l+1]
# fibre polynomial C(k*, X) (over K0)
Ky, Y = polynomial_ring(K0, "Y")
fib = sum(KE[j][1] * Y^(j - 1) for j in 1:325)
println("fibre degree ", degree(fib), "  (sheets at X = infinity: ", 324 - degree(fib), ")")
# multiple points: factor over Q (rational base), or the norm to Q (quadratic base), with FLINT
pts = []
if degree(K0) == 1
    fq = Qx([coeff(coeff(fib, i), 0) for i in 0:degree(fib)])
    for (h, mu) in factor(fq)
        degree(h) == 0 && continue
        println("  irreducible factor of degree $(degree(h)) with multiplicity $mu", degree(h) == 1 ? " root $(-coeff(h,0)//coeff(h,1))" : "")
        mu >= 2 || continue
        hK = sum(K0(coeff(h, i)) * Y^i for i in 0:degree(h))
        for (L, emb, z, m) in extend(K0, hK)
            push!(pts, ("X*=root of deg $(degree(h)) factor, field deg $(degree(L))", L, emb, z, mu))
        end
    end
else
    # norm N(X) = Res_a(q(a), C(a, X)) over Q
    QXa, Xa = polynomial_ring(Qx, "Xa")
    liftc(u) = nfpoly(u)
    Fa = sum(Qx(liftc(coeff(fib, i))) * Xa^i for i in 0:degree(fib))
    # resultant in a: treat as polynomial in a with coefficients in Q[X]
    QX, XX = polynomial_ring(QQ, "XX"); RaX, aa = polynomial_ring(QX, "aa")
    Fswap = sum(sum(coeff(liftc(coeff(fib, i)), l) * XX^i for i in 0:degree(fib)) * aa^l for l in 0:1)
    Nq = resultant(RaX([QX(10), QX(-15), QX(6)]), Fswap)
    for (h, mu) in factor(Nq)
        degree(h) == 0 && continue
        println("  norm factor of degree $(degree(h)) with multiplicity $mu")
    end
    # the point X* = a: multiplicity by synthetic division in K0[Y]
    function mult_at(f, a)
        m = 0
        while true
            qq, r = divrem(f, Y - a)
            iszero(r) || return m
            f = qq; m += 1
        end
    end
    mu = mult_at(fib, a0)
    println("  multiplicity of X* = k* (= a): $mu")
    mu >= 2 && push!(pts, ("X*=a", K0, identity, a0, mu))
end
324 - degree(fib) >= 1 && push!(pts, ("X*=infinity", K0, identity, :inf, 324 - degree(fib)))
for (lab, L, emb, z, mu) in pts
    println("point: $lab, multiplicity $mu", z === :inf ? "" : ", X* = $z")
end
# local table at a point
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
            # coefficients in L: components along the power basis of L, shift via Taylor sum with FLINT derivatives
            d = degree(L); vals = [emb(KE[j][l+1]) for j in 1:325]
            comps = [Qx([coeff(vals[j], m) for j in 1:325]) for m in 0:d-1]
            if z === :inf
                for j in 0:324; G[l+1, j+1] = vals[325-j]; end
            else
                acc = [zero(L) for _ in 1:325]
                gL = gen(L); zp = one(L)
                der = copy(comps)
                for ll in 0:324
                    all(iszero, der) && break
                    # term z^ll * (sum_m gL^m der_m) / ll!   (der_m already divided by ll!)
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
results = []
for (lab, L, emb, z, mu) in pts
    (only != "" && !occursin(only, lab)) && continue
    println("=== tree at $lab (multiplicity $mu)"); flush(stdout)
    t0 = time()
    G = table_at(L, emb, z)
    nd = Node(L, G, S, Step[], "", [emb(a0), z])
    empty!(PRUNED)
    leaves = expand(nd)
    tot = sum(p[2] for p in PRUNED; init = 0) ÷ degree(K0)
    for lf in leaves
        E = prod(s.e for s in lf.path; init = 1)
        d = degree(lf.L) ÷ degree(K0)
        tot += E * d
        println("  leaf:", lf.desc, "  e=$E  branches(per base root)=$d  S=$(lf.S)")
    end
    println("  sheets accounted: $tot of $mu, time ", round(time() - t0, digits = 1)); flush(stdout)
    push!(results, (lab, leaves))
end

# ---- stage 2: exact source series and tau along every leaf (ENV SERIES = relative precision) ----
if get(ENV, "SERIES", "0") != "0"
    include(joinpath(@__DIR__, "branchseries.jl"))
    PRECS = [parse(Int, x) for x in split(ENV["SERIES"], ",")]
    lv(x) = isempty(x.c) ? "zero(>=$(absprec(x)))" : string(x.v)
    println("=== series stage, relative precisions $PRECS")
    for (lab, leaves) in results, lf in leaves
        t0 = time()
        E = prod(s.e for s in lf.path; init = 1); d = degree(lf.L) ÷ degree(K0)
        onlyl = get(ENV, "ONLY", "")
        if onlyl != "" && !(strip(lf.desc) in strip.(split(onlyl, ";")))
            continue
        end
        if degree(lf.L) > parse(Int, get(ENV, "MAXDEG", "16"))
            println("leaf", lf.desc, " | e=$E branches=$d | skipped (field degree $(degree(lf.L)))"); flush(stdout); continue
        end
        local R, k, X, found
        done = false
        for prec in PRECS
        try
            R, k, X, P, A = branch_kX(lf, base, prec)
        catch err
            println("leaf ", lf.desc, ": branch_kX failed at precision $prec: ", sprint(showerror, err)); continue
        end
        xst = lf.img[2]
        vX = xst === :inf ? "X^-1 order $(lv(inv(X)))" : "X-X* order $(lv(X - psconst(R, xst)))"
        found = try
            branch_source(R, k, X)
        catch err
            println("leaf ", lf.desc, ": source failed at precision $prec: ", sprint(showerror, err)); continue
        end
        if length(found) != 1
            println("leaf ", lf.desc, " e=$E d=$d: ", length(found), " source solutions found at precision $prec (expected 1)"); continue
        end
        f = found[1]
        res = try
            sp = source_point(k, X, f.D, f.T, f.s, f.be, f.c, MD; want_op = false)
            Eok = all(x -> isempty(x.c), sp.E)
            Emin = minimum(absprec(x) for x in sp.E)
            tau, bH = tau_ps(sp.f, sp.u)
            (tau, Eok, Emin, bH)
        catch err
            (nothing, false, sprint(showerror, err), nothing)
        end
        tau, Eok, Emin, bH = res
        ok = tau !== nothing && !isempty(tau.c) && Eok
        println("leaf", lf.desc, " | e=$E branches=$d | prec $prec | $vX | vD=$(lv(f.D)) vT=$(lv(f.T)) vc=$(lv(f.c)) vtau=",
                tau === nothing ? "fail" : lv(tau), " (tau abs.prec ", tau === nothing ? "-" : absprec(tau), ", det H order ", bH === nothing ? "-" : lv(bH), ")",
                " | E=0:$Eok (prec $Emin) Q(c)=0 to $(f.qprec) | simple D,c roots: $(f.okD),$(f.okc)",
                " | s0=", isempty(f.s.c) ? "0" : (f.s.v == 0 ? string(f.s.c[1]) : "ord $(f.s.v)"),
                " be0=", isempty(f.be.c) ? "0" : (f.be.v == 0 ? string(f.be.c[1]) : "ord $(f.be.v)"),
                " T0=", isempty(f.T.c) ? "0" : (f.T.v == 0 ? string(f.T.c[1]) : "ord $(f.T.v)"),
                " | ", round(time() - t0, digits = 1), "s")
        if get(ENV, "EXTRA", "0") == "1"
            println("   extra: v(T-X)=", lv(f.T - X), " v(T-k)=", lv(f.T - k), " v(X-k)=", lv(X - k), " v(s-3)=", lv(f.s - 3), " v(beta)=", lv(f.be),
                    " v(beta+2s-6)=", lv(f.be + 2 * f.s - 6), " v(n1)=", lv(f.n[1]), " v(D-T)=", lv(f.D - f.T), " D0=", isempty(f.D.c) ? "0" : (f.D.v == 0 ? string(f.D.c[1]) : "ord $(f.D.v)"))
        end
        flush(stdout)
        ok && (done = true; break)
        end
        done || continue
            if get(ENV, "NUMCHECK", "0") == "1" && length(found) == 1
                try
                    nc = numcheck(lf, R, k, X, base, Cint)
                    println("   numcheck [N] (slopes of log10|.| per decade of t): vD=$(nc.vD) vT=$(nc.vT) vc=$(nc.vc) vtau=$(nc.vtau) | Newton move rel $(nc.dX) | selection residual $(nc.sel) vs next $(nc.sel2)")
                catch err
                    println("   numcheck failed: ", sprint(showerror, err))
                end
                flush(stdout)
            end
    end
end
