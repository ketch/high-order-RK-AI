# Claim 3: interpolate H_raw mod p from the worker files, find its simple layer, and check every point.
# usage: julia hsolve.jl remaining.json p valuefile1 valuefile2 ...
include("modcommon.jl")
path = ARGS[1]; p = parse(Int, ARGS[2]); files = ARGS[3:end]
S = mod_setup(path, p)
Fp = S.Fp
Rk, kv = polynomial_ring(Fp, "k")
# values at k = omega^i (i = 0..65535) and at k = 0 (i = -1)
N = 65536
yv = fill(-1, N); y0 = nothing; drops = 0; om = 0
for f in files, line in eachline(f)
    t = parse.(Int, split(line))
    if t[4] != 29 || t[5] != 480
        global drops += 1
    end
    if t[1] < 0
        global y0 = t[3]
    else
        yv[t[1]+1] = t[3]
        t[1] == 1 && (global om = t[2])
    end
end
@assert all(>=(0), yv) && y0 !== nothing
println("p = ", p, ": values at all ", N, " powers of omega = ", om, " and at k = 0; points with a degree drop (formal resultant used): ", drops)
# inverse NTT (plain O(N log N) radix-2 over Int)
function ntt!(a, w, p)
    n = length(a)
    j = 0
    for i in 1:n-1
        bit = n >> 1
        while j & bit != 0
            j ⊻= bit; bit >>= 1
        end
        j ⊻= bit
        if i < j
            a[i+1], a[j+1] = a[j+1], a[i+1]
        end
    end
    len = 2
    while len <= n
        wl = powermod(w, div(n, len), p)
        for i in 0:len:n-1
            wn = 1
            for t in 0:div(len, 2)-1
                u = a[i+t+1]; v = mod(a[i+t+div(len, 2)+1] * wn, p)
                a[i+t+1] = mod(u + v, p); a[i+t+div(len, 2)+1] = mod(u - v, p)
                wn = mod(wn * wl, p)
            end
        end
        len <<= 1
    end
    return a
end
coef = ntt!(copy(yv), invmod(om, p), p)
ninv = invmod(N, p)
coef = [mod(c * ninv, p) for c in coef]
NB = 47400
println("coefficients of degree > ", NB, " all zero: ", all(iszero, coef[NB+2:end]))
@assert all(iszero, coef[NB+2:end])
println("value at k = 0 agrees with the interpolant: ", coef[1] == y0)
@assert coef[1] == y0
H = Rk([Fp(c) for c in coef[1:NB+1]])
println("deg H_raw = ", degree(H))
println("ord_k H_raw at k = 0: ", findfirst(i -> !iszero(coeff(H, i)), 0:degree(H)) - 1)
sqf = factor_squarefree(H)
layers = Dict{Int,Any}()
for (f, e) in sqf
    layers[e] = haskey(layers, e) ? layers[e] * f : f
end
println("squarefree layers (multiplicity: degree): ", sort([(e, degree(f)) for (e, f) in layers]))
println("sum multiplicity*degree = ", sum(e * degree(f) for (e, f) in layers))

# ---- derivatives and helpers ----
Rp = S.Rp
Ck = derivative(S.C, 1); Cx = derivative(S.C, 2)
mk = [derivative(m, 1) for m in S.m]; mx = [derivative(m, 2) for m in S.m]

function evalpt(f, kap, xp, kpow, xpow)
    F = parent(kap)
    r = zero(F)
    for (c, e) in zip(coefficients(f), exponent_vectors(f))
        r += F(lift(ZZ, c)) * kpow[e[1]+1] * xpow[e[2]+1]
    end
    return r
end
# reduce f(kappa, x) modulo Cx_kappa (polynomial in x over F)
function spec_mod(f, kpow, Fx, Cxk)
    F = base_ring(Fx); X = gen(Fx)
    xp = [one(Fx)]
    for _ in 1:degree(f, 2)
        push!(xp, mod(xp[end] * X, Cxk))
    end
    cs = [zero(F) for _ in 0:degree(f, 2)]
    for (c, e) in zip(coefficients(f), exponent_vectors(f))
        cs[e[2]+1] += F(lift(ZZ, c)) * kpow[e[1]+1]
    end
    return mod(sum(cs[j] * xp[j] for j in eachindex(cs)), Cxk)
end

# analyse one irreducible factor h of a layer; returns a NamedTuple of checks
function analyse(h; simple = true)
    d = degree(h)
    F, kap = finite_field(h, "kap")
    Fx, X = polynomial_ring(F, "X")
    kpow = [one(F)]; for _ in 1:84; push!(kpow, kpow[end] * kap); end
    Cxk = spec_x(S.C, kap, Fx)
    @assert degree(Cxk) == 29
    mxk = [spec_mod(mj, kpow, Fx, Cxk) for mj in S.m]
    Dm = mod(eval_cached(S.dsc, [KVEC[j] * mxk[j] for j in 1:7], Fx), Cxk)
    g = gcd(Cxk, Dm)
    res = Dict{Symbol,Any}(:deg => d, :gcddeg => degree(g))
    if degree(g) != 1
        return res
    end
    x0 = -coeff(g, 0) // coeff(g, 1)
    xpow = [one(F)]; for _ in 1:48; push!(xpow, xpow[end] * x0); end
    ev(f) = evalpt(f, kap, x0, kpow, xpow)
    res[:C] = iszero(ev(S.C)); res[:Cx] = !iszero(ev(Cx))
    vv = [ev(a) for a in S.v]
    mm = [ev(a) for a in S.m]
    res[:v1v5] = !iszero(vv[1]) && !iszero(vv[5])
    res[:rankloss] = all(iszero, mm)
    if !simple
        return res
    end
    Fc, c = polynomial_ring(F, "c")
    Phi = sum(KVEC[j] * mm[j] * c^(j - 1) for j in 1:7)
    res[:extreme] = !iszero(mm[1]) && !iszero(mm[7])
    gg = gcd(Phi, derivative(Phi))
    res[:gcdPhi] = degree(gg)
    degree(gg) == 1 || return res
    c0 = -coeff(gg, 0) // coeff(gg, 1)
    res[:c0nz] = !iszero(c0)
    res[:Phi0] = iszero(Phi(c0)) && iszero(derivative(Phi)(c0))
    # Jacobian of (C, Phi, Phi_c) in (k, x, c)
    cp = [c0^(j - 1) for j in 1:7]
    Phik = sum(KVEC[j] * ev(mk[j]) * cp[j] for j in 1:7)
    Phix = sum(KVEC[j] * ev(mx[j]) * cp[j] for j in 1:7)
    Phic = derivative(Phi)(c0)
    Phicc = derivative(derivative(Phi))(c0)
    Phick = sum(KVEC[j] * ev(mk[j]) * (j - 1) * (j >= 2 ? c0^(j - 2) : zero(F)) for j in 1:7)
    Phicx = sum(KVEC[j] * ev(mx[j]) * (j - 1) * (j >= 2 ? c0^(j - 2) : zero(F)) for j in 1:7)
    Jm = matrix(F, 3, 3, [ev(Ck), ev(Cx), zero(F), Phik, Phix, Phic, Phick, Phicx, Phicc])
    detJ = det(Jm)
    res[:jac] = !iszero(detJ)
    res[:jacformula] = detJ == (ev(Ck) * Phix - ev(Cx) * Phik) * Phicc
    res[:guards] = all(!iszero, [ev(a) for a in S.nz]) && all(!iszero, [ev(a) for a in S.hank]) &&
                   !iszero(kap) && !iszero(kap - 1) && !iszero(x0)
    fphys = [vv[i] * c0^(5 - i) for i in 1:5]
    Fy, _ = polynomial_ring(F, "G")
    P7, P12 = prefix_polys(fphys, Fy)
    res[:prefixdeg] = (degree(P7), degree(P12))
    res[:prefixgcd] = degree(gcd(P7, P12))
    return res
end

simple_ok(r) = r[:gcddeg] == 1 && r[:C] && r[:Cx] && r[:v1v5] && !r[:rankloss] && r[:extreme] && r[:gcdPhi] == 1 &&
               r[:c0nz] && r[:Phi0] && r[:jac] && r[:jacformula] && r[:guards] && r[:prefixdeg] == (7, 12) && r[:prefixgcd] == 0

h1 = layers[1]
fac1 = factor(h1)
println("simple layer degree ", degree(h1), "; irreducible factor degrees ", sort([degree(f) for (f, e) in fac1]))
tot = 0
for (f, e) in sort(collect(fac1), by = t -> degree(t[1]))
    t0 = time()
    r = analyse(f)
    ok = simple_ok(r)
    println("  factor deg ", degree(f), ": ", ok ? "ALL CHECKS PASS" : "FAIL", "  ", r, "  (", round(time() - t0, digits = 1), " s)")
    flush(stdout)
    ok && (global tot += degree(f))
end
println("simple-layer points passing every check: ", tot, " of ", degree(h1))
if haskey(layers, 10)
    for (f, e) in factor(layers[10])
        r = analyse(f; simple = false)
        println("  multiplicity-10 factor deg ", degree(f), ": ", r)
    end
end
