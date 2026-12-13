# Q14: critical fibres of both node projections on the I-alpha source curve C(D,T) (own C from ia_curve.jl).
# Exact Res_T(C, C_T) and Res_T(C, C_D) over Z[D], exact factorization, exact number-field analysis of the
# small base factors, and residue-place tests (own primes) on the large base factors.
# usage: julia ia_crit.jl data/C_ia.txt PSTART
include(joinpath(@__DIR__, "src.jl"))
include(joinpath(@__DIR__, "places.jl"))
Cd = read_curve(ARGS[1]); pstart = parse(Int, ARGS[2])
C, Zx, Zxy = to_zz2(Cd)        # x = D, y = T
x = gen(Zx)
CT = derivative(C)
CD = map_coefficients(derivative, C; parent = Zxy)
println("C: deg_T ", degree(C), ", deg_D ", maximum(degree(c) for c in coefficients(C)))
results = Dict()
for (name, Cx, dx) in (("C_T", CT, 2), ("C_D", CD, 1))
    t0 = time()
    R = resultant(C, Cx)
    println(name, ": Res_T(C, ", name, ") degree ", degree(R), " computed in ", round(time() - t0, digits = 1), " s; max coefficient bits ", maximum(nbits(c) for c in coefficients(R)))
    # remove the powers of D and D - 1 only
    e0 = 0; while iszero(R(ZZ(0))); R = divexact(R, x); e0 += 1; end
    e1 = 0; while iszero(R(ZZ(1))); R = divexact(R, x - 1); e1 += 1; end
    println("  removed D^", e0, " (D-1)^", e1, "; remaining degree ", degree(R))
    t0 = time()
    fac = factor(R)
    println("  factored in ", round(time() - t0, digits = 1), " s; unit/content ", unit(fac))
    lst = sort([(degree(h), e, h) for (h, e) in fac], by = z -> (z[1], z[2]))
    for (d, e, h) in lst
        println("  base factor degree ", d, " multiplicity ", e, d <= 2 ? "  = $h" : "")
    end
    results[name] = (lst, Cx, dx)
end
# the shared large factors
bigT = [z[3] for z in results["C_T"][1] if z[1] > 2]
bigD = [z[3] for z in results["C_D"][1] if z[1] > 2]
for h in bigD, g in bigT
    h == g && println("common large factor of degree ", degree(h))
end
lcC = leading_coefficient(C)
println("leading coefficient C_18(D): degree ", degree(lcC), ", factors ", [(degree(h), e) for (h, e) in factor(lcC)])

# ---- small base factors: exact computation over Q or the quadratic field ----
function strip_nodes(g, q)   # remove from g every root of q
    while true
        w = gcd(g, q)
        degree(w) == 0 && return g
        g = divexact(g, w)
    end
end
function guard_ok(Dv, Tv)   # D T (D-1)(T-1)(D-T) != 0
    !iszero(Dv) && !iszero(Tv) && !iszero(Dv - 1) && !iszero(Tv - 1) && !iszero(Dv - Tv)
end
Qx, X = polynomial_ring(QQ, "X")
for name in ("C_T", "C_D")
    lst, Cx, dx = results[name]
    for (d, e, h) in lst
        (d > 2 || d == 0) && continue
        hq = map_coefficients(QQ, h; parent = Qx)
        K, r = number_field(hq, "r")
        KT, Tk = polynomial_ring(K, "T")
        ev(P) = KT([K(0) + sum(K(coeff(c, i)) * r^i for i in 0:degree(c); init = K(0)) for c in coefficients(P)])
        Ck = ev(C); Cxk = ev(Cx)
        g = gcd(Ck, Cxk)
        # strip every node violating the guard T (T-1)(T-D) != 0 (D is not 0 or 1 on these factors)
        gs = strip_nodes(g, Tk * (Tk - 1) * (Tk - r))
        println(name, " small base ", h, " (multiplicity ", e, "): deg C(D,.) = ", degree(Ck), ", common-node gcd degree ", degree(g),
                ", after removing guard-violating nodes ", degree(gs))
        if degree(gs) > 0
            gs2 = strip_nodes(gs, Tk - (1 - r))
            println("   remaining guarded nodes: ", gs, "; all satisfy D+T=1: ", degree(gs2) == 0)
        end
    end
end

# ---- large base factors: residue places with own primes ----
function large_check(name, h, Cx, dx; pfrom = pstart, want = 1)
    found = 0
    p = pfrom
    lcx = leading_coefficient(C)
    while found < want
        p = Int(next_prime(ZZ(p) + 1))
        rs = simple_roots(h, p)
        isempty(rs) && continue
        F = Nemo.Native.GF(p)
        RT, Tt = polynomial_ring(F, "T")
        for r in rs
            Cb = map_coefficients(c -> F(c(ZZ(r))), C; parent = RT)
            Cxb = map_coefficients(c -> F(c(ZZ(r))), Cx; parent = RT)
            if degree(h) == degree(lcx) && iszero(lcx(ZZ(r)) % p)
                # the leading-coefficient factor: true degree 17 and affine gcd one
                ok = degree(Cb) == 17 && degree(gcd(Cb, Cxb)) == 0
                println(name, " degree-", degree(h), " factor (leading coefficient of C vanishes): place (p,D) = (", p, ",", r, "), deg C = ", degree(Cb), ", gcd(C, ", name, ") degree ", degree(gcd(Cb, Cxb)), " -> ", ok ? "no affine critical node" : "INCONCLUSIVE")
                ok && (found += 1)
                break
            end
            degree(Cb) == 18 || continue
            g = gcd(Cb, Cxb)
            degree(g) == 1 || continue
            T0 = Int(lift(ZZ, -coeff(g, 0) // coeff(g, 1)))
            D0 = r
            src = Fl -> begin
                Dv = Fl(D0); Tv = Fl(T0)
                guard_ok(Dv, Tv) || error("guard")
                s, be, n = ia_source(Dv, Tv)
                (Dv, Tv, s, be, n)
            end
            res = try
                scale_trace_test(p, src)
            catch err
                (ok = false, why = string(err))
            end
            println(name, " base degree ", degree(h), ": place (p,D,T) = (", p, ",", D0, ",", T0, "): unique residue node; ", res.ok ? "scale gcd degree $(res.gdeg), traces $(res.taus)" : "FAILED: $(res.why)")
            if res.ok
                found += 1
                break
            end
        end
    end
end
for name in ("C_D", "C_T")
    lst, Cx, dx = results[name]
    for (d, e, h) in lst
        d > 2 || continue
        large_check(name, h, Cx, dx; want = 2)   # two independent places per factor
    end
end
println("done")
