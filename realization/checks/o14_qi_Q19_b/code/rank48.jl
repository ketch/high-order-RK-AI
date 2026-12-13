# Degree-48 rank-loss orbit on the regular curve, exactly over Q (own code).
# 1. Candidates: common zeros of C and the two second differences SD1, SD2 (derived here from the ratios
#    r_i = i(i+1) v_{i+1}/((5-i) v_i)). Modular gcd of Res_x(C,SD1), Res_x(C,SD2), CRT + rational
#    reconstruction of G(k); exact factorization over Q gives the degree-48 factor L48.
# 2. x-coordinate: R(k) mod L48 from linear gcds over the residue fields of L48 mod p, CRT + rational
#    reconstruction.
# 3. Exact certificate over the number field Q(kappa) = Q[k]/L48: C(kappa, R(kappa)) = 0, all seven signed
#    cofactors m_j(v(kappa, R(kappa))) = 0, v_1 v_5 != 0. Reconstruction errors can only make step 3 fail.
include(joinpath(@__DIR__, "load.jl"))
include(joinpath(@__DIR__, "universal.jl"))
C, vv = load_regular(ARGS[1])
m_, n_, o_, h_, w_ = vv
SD1 = n_^2 * o_ - 8 * m_ * o_^2 + 12 * m_ * n_ * h_
SD2 = o_^2 * h_ - 6 * n_ * h_^2 + 10 * n_ * o_ * w_
# symbolic check of the second differences in free variables
let F = fraction_field(RV), v = gens(RV)
    r = [F(i * (i + 1) * v[i+1]) // F((5 - i) * v[i]) for i in 1:4]
    @assert (r[1] - 2r[2] + r[3]) * F(2 * v[1] * v[2] * v[3]) == F(v[2]^2 * v[3] - 8 * v[1] * v[3]^2 + 12 * v[1] * v[2] * v[4])
    @assert (r[2] - 2r[3] + r[4]) * F(v[2] * v[3] * v[4]) // 2 == F(v[3]^2 * v[4] - 6 * v[2] * v[4]^2 + 10 * v[2] * v[3] * v[5])
    println("second differences: identities checked")
end
cols(P) = [[coeff(P, [i, j]) for i in 0:degree(P, 1)] for j in 0:degree(P, 2)]   # x-columns, k-coefficients
CC, S1, S2 = cols(C), cols(SD1), cols(SD2)
dxC, dx1, dx2 = degree(C, 2), degree(SD1, 2), degree(SD2, 2)
bnd1 = dxC * degree(SD1, 1) + dx1 * degree(C, 1); bnd2 = dxC * degree(SD2, 1) + dx2 * degree(C, 1)
println("x-degrees ", (dxC, dx1, dx2), "; resultant k-degree bounds ", (bnd1, bnd2))

function modG(p)
    F = Native.GF(p); Fx, X = polynomial_ring(F, "X"); Fk, K = polynomial_ring(F, "K")
    tok(col) = Fk([F(numerator(c) * invmod(denominator(c), ZZ(p))) for c in col])
    CCp = [tok(c) for c in CC]; S1p = [tok(c) for c in S1]; S2p = [tok(c) for c in S2]
    spec(cs, k0) = Fx([evaluate(c, k0) for c in cs])
    xs = elem_type(F)[]; y1 = elem_type(F)[]; y2 = elem_type(F)[]
    k0 = F(0)
    while length(xs) <= max(bnd1, bnd2) + 5
        a = spec(CCp, k0); b1 = spec(S1p, k0); b2 = spec(S2p, k0)
        if degree(a) == dxC && degree(b1) == dx1 && degree(b2) == dx2
            push!(xs, k0); push!(y1, resultant(a, b1)); push!(y2, resultant(a, b2))
        end
        k0 += 1
    end
    R1 = interpolate(Fk, xs, y1); R2 = interpolate(Fk, xs, y2)
    @assert degree(R1) <= bnd1 && degree(R2) <= bnd2
    G = gcd(R1, R2)
    G
end

primes_used = ZZRingElem[]
function nextp(p); q = next_prime(p + 1); q; end
p = ZZ(2)^62
Gs = []; mod_ = ZZ(1); Gacc = nothing; Grec_old = nothing; Grec = nothing
deg0 = -1
while true
    global p = next_prime(p + 1)
    G = modG(Int(p))
    d = degree(G)
    if deg0 == -1 || d < deg0
        global deg0 = d; global Gacc = [ZZ(coeff(G, i).data) for i in 0:d]; global mod_ = p
        global Grec_old = nothing
        println("prime ", p, ": deg G = ", d, " (restart)")
        continue
    elseif d > deg0
        println("prime ", p, ": deg G = ", d, " > ", deg0, ", skipped"); continue
    end
    global Gacc = [crt(Gacc[i+1], mod_, ZZ(coeff(G, i).data), p) for i in 0:d]
    global mod_ *= p
    ok = true; rec = QQFieldElem[]
    for c in Gacc
        try; push!(rec, reconstruct(c, mod_)); catch; ok = false; break; end
    end
    if ok && Grec_old !== nothing && rec == Grec_old
        global Grec = rec; break
    end
    global Grec_old = ok ? rec : nothing
    println("prime ", p, ": accumulated ", nbits(mod_), " bits", ok ? " (reconstructed)" : "")
end
Qk, k = polynomial_ring(QQ, "k")
Gq = Qk(Grec)
println("G over Q: degree ", degree(Gq))
L48 = nothing
for (g, e) in factor(Gq)
    println("  factor degree ", degree(g), " multiplicity ", e, degree(g) <= 3 ? string("  ", g) : "")
    degree(g) == 48 && (global L48 = divexact(g, leading_coefficient(g)))
end
@assert L48 !== nothing
@assert all(e == 1 for (g, e) in factor(L48))   # irreducible
println("L48 irreducible over Q: ", length(factor(L48)) == 1, "; max coefficient bits ",
        maximum(nbits(numerator(coeff(L48, i))) + nbits(denominator(coeff(L48, i))) for i in 0:48))

# step 2: R(k) with x = R(k) mod L48
function modR(p)
    F = Native.GF(p); Fk, K = polynomial_ring(F, "K")
    tZ(c) = mod(numerator(c) * invmod(denominator(c), ZZ(p)), ZZ(p))
    tF(c) = F(tZ(c))
    Lp = Fk([tF(coeff(L48, i)) for i in 0:48])
    (degree(Lp) == 48 && degree(gcd(Lp, derivative(Lp))) == 0) || return nothing
    res = zero(Fk); M = one(Fk); parts = []
    for (phi, e) in factor(Lp)
        Fq, z = Native.finite_field(phi, "z")
        Fqx, X = polynomial_ring(Fq, "X")
        sp(cs) = Fqx([sum(Fq(tZ(c[i+1])) * z^i for i in 0:length(c)-1) for c in cs])
        g = gcd(gcd(sp(CC), sp(S1)), sp(S2))
        degree(g) == 1 || error("gcd of degree $(degree(g)) at a factor of L48 mod $p")
        r = -coeff(g, 0) // coeff(g, 1)
        rp = Fk([F(coeff(r, i)) for i in 0:degree(phi)-1])
        push!(parts, (phi, rp))
    end
    # CRT in F_p[k]
    for (phi, rp) in parts
        Q = divexact(Lp, phi)
        res += rp * Q * invmod(Q, phi)
    end
    rem(res, Lp)
end
macc = ZZ(1); Racc = nothing; Rold = nothing; Rrec = nothing
while true
    global p = next_prime(p + 1)
    Rp = modR(Int(p)); Rp === nothing && continue
    cs = [ZZ(coeff(Rp, i).data) for i in 0:47]
    global Racc = Racc === nothing ? cs : [crt(Racc[i], macc, cs[i], p) for i in 1:48]
    global macc *= p
    ok = true; rec = QQFieldElem[]
    for c in Racc
        try; push!(rec, reconstruct(c, macc)); catch; ok = false; break; end
    end
    if ok && Rold !== nothing && rec == Rold
        global Rrec = rec; break
    end
    global Rold = ok ? rec : nothing
    nbits(macc) % 2000 < 64 && println("R: ", nbits(macc), " bits")
end
println("R reconstructed: max coefficient bits ", maximum(nbits(numerator(c)) + nbits(denominator(c)) for c in Rrec))

# step 3: exact certificate over Q(kappa)
Kf, kap = number_field(L48, "kappa")
r = sum(Kf(Rrec[i+1]) * kap^i for i in 0:47)
evK(P) = (acc = zero(Kf); for (ev, cf) in zip(exponent_vectors(P), coefficients(P)); acc += Kf(cf) * kap^ev[1] * r^ev[2]; end; acc)
t0 = time()
Cv = evK(C)
println("C(kappa, R(kappa)) == 0: ", iszero(Cv), "  (", round(time() - t0, digits = 1), " s)")
vs = [evK(y) for y in vv]
println("v_i(kappa, R) nonzero: ", [!iszero(y) for y in vs])
ms = [evaluate(mi, vs) for mi in cofactors()]
println("all seven signed cofactors zero: ", all(iszero, ms))
dCx = evK(derivative(C, 2)); dCk = evK(derivative(C, 1))
println("smooth point of C (dC/dx, dC/dk nonzero): ", !iszero(dCx), " ", !iszero(dCk))
println("SD1, SD2 zero: ", iszero(evK(SD1)), " ", iszero(evK(SD2)))
println("L48 = ", L48)
println("RESULT rank orbit: degree 48, irreducible; exact certificate ",
        (iszero(Cv) && all(iszero, ms) && !iszero(vs[1]) && !iszero(vs[5])) ? "PASSED" : "FAILED")
