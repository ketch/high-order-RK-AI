# Points of a chart curve C_ab(a, b) = 0 over the roots of a polynomial psi(a), tested in the original chart
# coordinates: shape from the flag minors (F2: 5x5 minors of [h, q, t h, t q, J f]; F4: 3x3 minors of [h, q, t f'],
# f = h + lam q, each A_i + lam B_i), residue fiber check (engine.jl) at a degree-one place of Q(a)/psi.
#   julia chartpts.jl spec.json
# spec: name, flag, h, q (QP), curve (QP), psis: list of coefficient lists of psi (ascending, "n/d").
include("engine.jl")
using JSON
parseq(s) = (x = split(s, "/"); length(x) == 1 ? QQ(parse(BigInt, x[1])) : QQ(parse(BigInt, x[1]), parse(BigInt, x[2])))

function flagAB(flag, hv, qv)
    K = parent(hv[1])
    function mins(lamv)
        f = [hv[j] + lamv * qv[j] for j in 1:5]
        if flag == "F2"
            col(v, sh) = [ (i - sh >= 1 && i - sh <= 5) ? v[i-sh] : zero(K) for i in 1:6 ]
            Jf = [i >= 2 && i <= 6 ? f[i-1] * inv(K(i)) : zero(K) for i in 1:6]
            A = matrix(K, hcat(col(hv, 0), col(qv, 0), col(hv, 1), col(qv, 1), Jf))
            return [det(A[[r for r in 1:6 if r != d], :]) for d in 1:6]
        else
            tfp = [K(j) * f[j] for j in 1:5]
            A = matrix(K, hcat(hv, qv, tfp))
            out = elem_type(K)[]
            for r1 in 1:5, r2 in r1+1:5, r3 in r2+1:5
                push!(out, det(A[[r1, r2, r3], :]))
            end
            return out
        end
    end
    m0 = mins(zero(K)); m1 = mins(one(K))
    return m0, [m1[i] - m0[i] for i in 1:length(m0)]     # A_i, B_i
end

function main()
    spec = JSON.parsefile(ARGS[1]); name = spec["name"]; flag = spec["flag"]
    h = [QP(x) for x in spec["h"]]; q = [QP(x) for x in spec["q"]]; C = QP(spec["curve"])
    nb = degs(C)[2]
    primes = reverse([parse(Int, l) for l in readlines("primes61.txt")])
    for (n, ps) in enumerate(spec["psis"])
        Qx, X = polynomial_ring(QQ, "X")
        psi = Qx([parseq(s) for s in ps])
        @assert is_irreducible(psi)
        done = false; ntried = 0
        for p in primes
            ntried >= 4 && break
            F = GF(p); Fx, Y = polynomial_ring(F, "Y")
            any(iszero(F(denominator(coeff(psi, j)))) for j in 0:degree(psi)) && continue
            pF = Fx([F(numerator(coeff(psi, j))) * inv(F(denominator(coeff(psi, j)))) for j in 0:degree(psi)])
            (degree(pF) < degree(psi) || degree(gcd(pF, derivative(pF))) > 0) && continue
            r1 = [-coeff(g, 0) * inv(coeff(g, 1)) for (g, e) in factor(pF) if degree(g) == 1]
            isempty(r1) && continue
            a0 = r1[1]
            cs = [zero(F) for _ in 0:nb]
            for (i, j, nn, d) in C.t
                cs[j+1] += coefK(F, nn, d) * a0^i
            end
            Cb = Fx(cs)
            if iszero(Cb)
                println("[$name] psi $n: C_ab vanishes identically over a0 (vertical component)"); break
            end
            degree(Cb) < nb && continue
            res_all = []; ntried += 1
            println("[$name] psi $n: C_ab(a0, b) factors mod p (degree, multiplicity): ", [(degree(g), e) for (g, e) in factor(Cb)])
            for (L, b0) in all_roots(Cb)
                hv = [evalQP(x, L(a0), b0) for x in h]; qv = [evalQP(x, L(a0), b0) for x in q]
                A, B = flagAB(flag, hv, qv)
                idx = findfirst(i -> !(iszero(A[i]) && iszero(B[i])), 1:length(A))
                if idx === nothing
                    push!(res_all, (string(b0), :residue_pencil_point)); continue
                end
                fv = [B[idx] * hv[j] - A[idx] * qv[j] for j in 1:5]
                push!(res_all, (string(b0), fiber_check(fv)[1]))
            end
            println("[$name] psi $n = $psi: place p = $p, a0 = $a0: ", res_all)
            if all(x -> x[2] == :excluded, res_all)
                println("[$name] psi $n: all points of C_ab over the roots of psi excluded"); done = true; break
            end
        end
        done || println("[$name] psi $n: NOT settled by these places")
        flush(stdout)
    end
end
main()
