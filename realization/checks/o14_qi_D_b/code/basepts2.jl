# Q18: points of a chart curve C_ab(a,b) = 0 over the roots of psi(a) (base points of the compact shapes, list
# from o14_a2_endcharts_b2 NOTES Section 5 / specs basepts_chart*.json), tested in the original chart coordinates
# at a degree-one place of Q(a)/psi: ALL residue roots b0 of C_ab(a0, .) (full degree) are tested; shape from the
# flag minors (F2: 5x5 minors of [h, q, t h, t q, J f]; F4: 3x3 minors of [h, q, t f'], f = h + lam q, each
# A_i + lam B_i): B_i h - A_i q for the first pair nonzero at the residue; br2_test. Residue points at which all
# flag pairs vanish are reported (pencil points; treated exactly elsewhere).
#   julia basepts2.jl spec.json
using Nemo, JSON
include("br2.jl"); include("util.jl")
parseq(s) = (x = split(s, "/"); length(x) == 1 ? QQ(parse(BigInt, x[1])) : QQ(parse(BigInt, x[1]), parse(BigInt, x[2])))

function flagAB(flag, hv, qv)
    K = parent(hv[1])
    function mins(lamv)
        f = [hv[j] + lamv * qv[j] for j in 1:5]
        if flag == "F2"
            col(v, sh) = [(i - sh >= 1 && i - sh <= 5) ? v[i-sh] : zero(K) for i in 1:6]
            Jf = [i >= 2 && i <= 6 ? f[i-1] * inv(K(i)) : zero(K) for i in 1:6]
            A = matrix(K, hcat(col(hv, 0), col(qv, 0), col(hv, 1), col(qv, 1), Jf))
            return [det(A[[r for r in 1:6 if r != d], :]) for d in 1:6]
        else
            tfp = [K(j) * f[j] for j in 1:5]
            A = matrix(K, hcat(hv, qv, tfp))
            return [det(A[[r1, r2, r3], :]) for r1 in 1:5 for r2 in r1+1:5 for r3 in r2+1:5]
        end
    end
    m0 = mins(zero(K)); m1 = mins(one(K))
    return m0, [m1[i] - m0[i] for i in 1:length(m0)]
end

function main()
    spec = JSON.parsefile(ARGS[1]); name = spec["name"]; flag = spec["flag"]
    h = [QP(x) for x in spec["h"]]; q = [QP(x) for x in spec["q"]]; C = QP(spec["curve"])
    nb = qdegs(C)[2]
    plist = [p for p in 1000000007:2:1000300000 if is_prime(ZZ(p))]
    for (n, ps) in enumerate(spec["psis"])
        Qx, X = polynomial_ring(QQ, "X")
        psi = Qx([parseq(s) for s in ps]); @assert is_irreducible(psi)
        done = false; ntried = 0
        for p in plist
            ntried >= 4 && break
            F = GF(p); Fx, _ = polynomial_ring(F, "Y")
            any(iszero(F(denominator(coeff(psi, j)))) for j in 0:degree(psi)) && continue
            pF = Fx([F(numerator(coeff(psi, j))) * inv(F(denominator(coeff(psi, j)))) for j in 0:degree(psi)])
            degree(pF) == degree(psi) || continue
            r1 = [r for (L, r, m) in roots_closure(pF) if L === F && !iszero(derivative(pF)(r))]
            isempty(r1) && continue
            a0 = r1[1]
            cs = [zero(F) for _ in 0:nb]
            for (i, j, nn, d) in C.t; cs[j+1] += qcoef(F, nn, d) * a0^i; end
            Cb = Fx(cs)
            iszero(Cb) && (println("[$name] psi $n: vertical component"); break)
            degree(Cb) == nb || continue
            ntried += 1; res = []
            for (L, b0, m) in roots_closure(Cb)
                hv = [qeval(x, L(a0), b0) for x in h]; qv = [qeval(x, L(a0), b0) for x in q]
                A, B = flagAB(flag, hv, qv)
                idx = findfirst(i -> !(iszero(A[i]) && iszero(B[i])), 1:length(A))
                if idx === nothing
                    push!(res, (degree(L), m, :residue_pencil_point)); continue
                end
                fv = [B[idx] * hv[j] - A[idx] * qv[j] for j in 1:5]
                push!(res, (degree(L), m, br2_test(fv)[1]))
            end
            println("[$name] psi $n = $psi: place p = $p, a0 = $a0: residue roots of C_ab(a0, .) (field degree, multiplicity, result): ", res)
            if all(x -> x[3] == :excluded, res)
                println("[$name] psi $n: all points excluded"); done = true; break
            end
        end
        done || println("[$name] psi $n: not settled by these places (see the residue list)")
        flush(stdout)
    end
end
main()
