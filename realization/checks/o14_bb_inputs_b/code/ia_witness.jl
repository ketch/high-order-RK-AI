# Checker B (o14_bb_inputs_b), item 1: exact witnesses of rank four and invertible H on the I-alpha source curve.
# usage: julia ia_witness.jl CURVE D0num D0den [...more D0 pairs]
#   CURVE: own exact I-alpha curve C(D,T) of realization/checks/o14_round5_b (lines "i j coeff" for D^i T^j).
# On the fibre D = D0 (a rational number) we work in QQ[T]/C(D0,T) (degree 18), build the source by our own I-alpha
# equations (bb/README "I-alpha": n_j = j(j-1), j = 3..6; rows 5, 6 give s, beta; rows 4, 3, 2 give n_2, n_1, n_0),
# the common scale from the first subresultant, f, v = D_z f, and the division-free trace data; Delta (pivot
# columns 1-4) and det H are certified units by gcd 1 with C modulo a prime (C keeping its degree).
include(joinpath(@__DIR__, "src_own.jl"))

function source_ia(Dv, Tv)
    n = Dict{Int,Any}(3 => Dv^0 * 6, 4 => Dv^0 * 12, 5 => Dv^0 * 20, 6 => Dv^0 * 30)
    acoef(j) = j * Dv * n[j-1] - (j + 1) * n[j]
    bcoef(j) = -n[j]
    rcoef(j) = -(j * (j - 1) * Dv * Tv * n[j-2] - j * (j + 1) * (Dv + Tv) * n[j-1] + (j + 1) * (j + 2) * n[j])
    del = acoef(5) * bcoef(6) - acoef(6) * bcoef(5)
    s = (rcoef(5) * bcoef(6) - rcoef(6) * bcoef(5)) // del
    be = (acoef(5) * rcoef(6) - acoef(6) * rcoef(5)) // del
    for j in 4:-1:2
        rest = j * (Dv * s - (j + 1) * (Dv + Tv)) * n[j-1] + ((j + 1) * (j + 2 - s) - be) * n[j]
        n[j-2] = -rest // (j * (j - 1) * Dv * Tv)
    end
    all(j -> iszero(j * (j - 1) * Dv * Tv * n[j-2] + j * (Dv * s - (j + 1) * (Dv + Tv)) * n[j-1] + ((j + 1) * (j + 2 - s) - be) * n[j]), 2:6) ||
        error("rows")
    return s, be, n
end

lines = readlines(ARGS[1])
R, Tx = polynomial_ring(QQ, "T")
Fr = fraction_field(R)
md = moment_data(); _, Mi, w0, wJ, wf1 = md
const PR = 4611686018427387847
Fp = Nemo.Native.GF(PR); Rp, _ = polynomial_ring(Fp, "x")
modp(q) = Rp([Fp(numerator(coeff(q, i))) * inv(Fp(denominator(coeff(q, i)))) for i in 0:degree(q)])
for k in 2:2:length(ARGS)
    D0 = QQ(parse(Int, ARGS[k]), parse(Int, ARGS[k+1]))
    C0 = zero(R)
    for l in lines
        i, jj, cc = split(l)
        C0 += QQ(parse(BigInt, cc)) * D0^parse(Int, i) * Tx^parse(Int, jj)
    end
    Cp = modp(C0)
    println("D0 = $D0: deg_T C = ", degree(C0), ", squarefree mod p: ", degree(gcd(Cp, derivative(Cp))) == 0, ", degree kept mod p: ", degree(Cp) == degree(C0))
    s, be, n = source_ia(Fr(D0), Fr(Tx))
    # scale polynomials over Q(T), cleared
    Pc = [zero(Fr) for _ in 0:6]; Qc = [zero(Fr) for _ in 0:7]
    Dv = Fr(D0); Tv = Fr(Tx)
    Pc[1] = -n[0]
    for j in 1:6
        Pc[j+1] += Fr(w0[j]) * n[j]
    end
    for j in 1:6
        Jj = Fr(wJ[j]) * n[j]; Fj = Fr(wf1[j]) * n[j]
        Qc[j+2] += Dv * Tv * Jj; Qc[j+1] += Dv * Fr(QQ(1, 56)) * Fj; Qc[j+2] -= Dv * Tv * Fr(QQ(1, 56)) * Fj
    end
    Qc[1] += Dv * (s - 2) * n[0] - 2 * Tv * n[0] - (2 * (s - 3) + be) * n[1]
    lP = reduce(lcm, [denominator(x) for x in Pc]); lQ = reduce(lcm, [denominator(x) for x in Qc])
    P = [numerator(x * lP) for x in Pc]; Q = [numerator(x * lQ) for x in Qc]
    S10, S11 = first_subresultant(P, Q, R)
    K, Tg = number_field(C0, "T"; check = false, cached = false)
    unit(x) = degree(gcd(modp(rem(x, C0)), Cp)) == 0
    println("   units: S11 ", unit(S11), ", T ", unit(Tx), ", clearing factors ", unit(lP) && unit(lQ),
            ", moment denominators ", unit(reduce(lcm, [denominator(n[j]) for j in 0:6])))
    cn = K(-S10); cd = K(S11)
    println("   P(c) = Q(c) = 0: ", iszero(sum(K(P[k+1]) * cn^k * cd^(6 - k) for k in 0:6)) && iszero(sum(K(Q[k+1]) * cn^k * cd^(7 - k) for k in 0:7)))
    ell = reduce(lcm, [denominator(n[j]) for j in 0:6])
    nt = Dict(j => K(numerator(n[j] * ell)) for j in 0:6)
    f = zpoly(K)
    for i in 1:6
        f[i+1] = sum(cq(cn, Mi[i, j]) * cn^j * cd^(6 - j) * nt[j] for j in 1:6)
    end
    zn = cd - cn * Tg; zd = cd                       # z = 1 - c T
    v = Dop_h(zn, zd, f)
    tr = trace_h(f, v, [1, 2, 3, 4], (5, 6))
    lif(x) = R([coeff(x, i) for i in 0:degree(K)-1])
    println("   Delta (columns 1-4) unit on the fibre: ", unit(lif(tr.Delta)), "; det H unit: ", unit(lif(tr.d)),
            "; membership: ", all(iszero, tr.memb), "; tau unit: ", unit(lif(tr.taun)))
end
