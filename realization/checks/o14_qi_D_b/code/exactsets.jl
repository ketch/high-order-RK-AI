# Q18: exact (characteristic-zero) branch-2 test on finite sets of chart points, by gcds over the base field
# K1 = Q or Q(a) (a root of the chart condition), without factoring over number fields.
#   julia exactsets.jl spec.json [set indices...]
# A set is m1(a) = 0 (K1 = Q[a]/m1, m1 irreducible) and m2(a,b) = 0. Mode "flag": variable z = b, modulus P = m2,
# shape f(z) = B_k h - A_k q for the first flag pair k that is nonzero at the point (split by gcds).
# Mode "pencil" with m2 linear in b: base point b0 in K1, variable z = lambda, modulus = squarefree part of the tail
# T(lambda) (formal degree 5), shape h + lambda q; lambda = oo (shape q) is tested as one more point if deg T < 5.
# [P] For a modulus P(z) over K1 and a shape f(z) in K1[z]^5 (both exact), the points (roots of P) are split:
#   Z  = gcd(P, f_1 f_5):  f_1 f_5 = 0 there (guard; inadmissible);
#   Rk = gcd(P', M_1..M_7): rank Q(f) < 6 there (inadmissible);
#   D  = Res_c(Phi, Phi')/(K_7 M_7), the homogeneous discriminant of the binary sextic Phi;
#   G  = gcd(P'', D): the points at which Phi has a repeated root in P^1. A branch-2 solution needs a repeated
#        nonzero finite root, so every point of P'' / G is excluded. G is reported for a further test.
using Nemo
include("br2.jl"); include("util.jl")

function load_chart(dir, i, F)
    d = JSON.parsefile(joinpath(dir, "chart$(i)_$(F).json"))
    (h=[QP(x) for x in d["h"]], q=[QP(x) for x in d["q"]], A=[QP(x) for x in d["A"]], B=[QP(x) for x in d["B"]])
end

function sqfree(P)
    g = gcd(P, derivative(P)); divexact(P, g)
end

function minorsR(f)
    R = parent(f[1])
    Q = zero_matrix(R, 7, 6)
    for j in 1:5
        Q[j, 1] = f[j]; Q[j+1, 2] = f[j]; Q[j+2, 3] = f[j]
        Q[j+1, 4] = f[j] * QQ(1, j + 1); Q[j+2, 5] = f[j] * QQ(1, j + 1)
        Q[j+2, 6] = f[j] * QQ(1, (j + 1) * (j + 2))
    end
    [(-1)^(j - 1) * det(Q[[r for r in 1:7 if r != j], :]) for j in 1:7]
end

# analyse modulus P (over K1) with shape f in K1[z]^5; returns description
function analyse(P, f; label="")
    P = sqfree(P)
    out = Dict{String,Any}("deg" => degree(P))
    Z = gcd(P, rem(f[1] * f[5], P))
    out["f1f5=0"] = degree(Z)
    P1 = divexact(P, Z)
    if degree(P1) == 0
        out["G"] = 0; return out, nothing
    end
    M = [rem(m, P1) for m in minorsR(f)]
    Rk = reduce(gcd, M; init=P1)
    out["rank<6"] = degree(Rk)
    P2 = divexact(P1, Rk)
    if degree(P2) == 0
        out["G"] = 0; return out, nothing
    end
    Rz = parent(P2)
    Rc, c = polynomial_ring(Rz, "c"; cached=false)
    Phi = sum(KC[j] * M[j] * c^(j - 1) for j in 1:7)
    if degree(Phi) == 6
        S = resultant(Phi, derivative(Phi))
        D = divexact(S, KC[7] * M[7])
    else
        # M_7 = 0 identically modulo P2 (as a polynomial remainder): homogeneous discriminant of a sextic with
        # a_6 = 0 is (a_5)^2 times the discriminant of the quintic, up to a constant
        lo = degree(Phi)
        S = resultant(Phi, derivative(Phi))
        D = S * leading_coefficient(Phi)
        out["note"] = "M7 = 0 mod P2; deg Phi = $lo"
    end
    G = gcd(P2, rem(D, P2))
    out["G"] = degree(G)
    return out, (degree(G) > 0 ? (G, f, M) : nothing)
end

function main()
    spec = JSON.parsefile(ARGS[1])
    ch = load_chart(get(spec, "datadir_local", "team_b/data"), spec["chart"], spec["flag"])
    sel = length(ARGS) > 1 ? [parse(Int, x) for x in ARGS[2:end]] : collect(1:length(spec["sets"]))
    Qa, ax = polynomial_ring(QQ, "a")
    for si in sel
        st = spec["sets"][si]
        m1 = QP(st["tri"][1]); m2 = QP(st["tri"][2]); mode = st["mode"]
        @assert get(st, "order", "ab") == "ab"
        m1p = sum((QQ(n, d) * ax^i for (i, j, n, d) in m1.t); init=zero(Qa))
        @assert is_irreducible(m1p)
        if degree(m1p) == 1
            K1 = QQ; a0 = -coeff(m1p, 0) // coeff(m1p, 1)
        else
            K1, a0 = number_field(m1p, "al")
        end
        Kz, z = polynomial_ring(K1, "z")
        ev(P::QP, bval) = sum((K1(QQ(n, d)) * a0^i * bval^j for (i, j, n, d) in P.t); init=zero(parent(bval)))
        println("set $si ($(st["label"][1:min(end,50)])): mode $mode, base field degree $(degree(m1p))")
        if mode == "flag"
            P = sqfree(ev(m2, z))
            hv = [ev(x, z) for x in ch.h]; qv = [ev(x, z) for x in ch.q]
            rest = P
            for k in 1:length(ch.A)
                degree(rest) == 0 && break
                Ak = rem(ev(ch.A[k], z), rest); Bk = rem(ev(ch.B[k], z), rest)
                gk = gcd(rest, gcd(Ak, Bk))
                piece = divexact(rest, gk)
                if degree(piece) > 0
                    f = [Bk * hv[j] - Ak * qv[j] for j in 1:5]
                    res, G = analyse(piece, f)
                    println("   pair $k: points $(degree(piece)): ", res)
                    G === nothing || println("      REPEATED-ROOT PIECE of degree $(degree(G[1])): ", G[1])
                end
                rest = gk
            end
            degree(rest) > 0 && println("   points where all flag pairs vanish: $(degree(rest))")
        else
            mb = ev(m2, z); @assert degree(mb) == 1
            b0 = -coeff(mb, 0) // coeff(mb, 1)
            hv = [ev(x, Kz(b0)) for x in ch.h]; qv = [ev(x, Kz(b0)) for x in ch.q]
            # tail T(lambda) exactly, formal degree 5
            fz = [hv[j] + z * qv[j] for j in 1:5]
            Qm = zero_matrix(Kz, 7, 7)
            for j in 1:5
                Qm[j, 1] = fz[j]; Qm[j+1, 2] = fz[j]; Qm[j+2, 3] = fz[j]
                Qm[j+1, 4] = fz[j] * QQ(1, j + 1); Qm[j+2, 5] = fz[j] * QQ(1, j + 1)
                Qm[j+2, 6] = fz[j] * QQ(1, (j + 1) * (j + 2)); Qm[j+2, 7] = qv[j] * QQ(1, (j + 1) * (j + 2))
            end
            T = det(Qm)
            println("   tail degree $(degree(T)) in lambda (formal 5)")
            if iszero(T)
                println("   FREE PENCIL"); continue
            end
            res, G = analyse(T, fz)
            println("   finite lambda: ", res)
            G === nothing || println("      REPEATED-ROOT PIECE of degree $(degree(G[1])): ", G[1])
            if degree(T) < 5
                res2, G2 = analyse(z, [Kz(x) for x in qv])     # lambda = oo: the single shape q (z = 0 dummy)
                println("   lambda = oo (shape q): ", res2)
            end
        end
        flush(stdout)
    end
end
main()
