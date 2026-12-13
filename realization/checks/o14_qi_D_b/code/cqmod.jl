# Q18, common-quartic component: F(k) = Res_x^(3,dxE)(C3, E) modulo primes, E(k,x) = Res_z^(3,66)(Tt, S),
# S = Res_c^(6,5)(Phi, Phi') with the integer-scaled minors of Q((t - z) q*), definitions in cqprep.jl.
# F(k0) = lc_x C3(k0)^dxE prod_{x0} E(k0,x0) (field norms), E(k0,x0) = lc_z Tt^(66 - deg S) Res(Tt, S).
#   julia cqmod.jl p1 p2 ...  -> cq/F_p<p>.txt
using Nemo, JSON
const KC = [1, -27, 225, -825, 1485, -1287, 429]

function sylv(F, G, m, n)
    L = parent(F[1]); N = m + n; S = zero_matrix(L, N, N)
    for r in 1:n, j in 0:m; S[r, r+j] = F[m-j+1]; end
    for r in 1:m, j in 0:n; S[n+r, r+j] = G[n-j+1]; end
    det(S)
end

function Sz(qs, Lz)     # qs: q* coefficients (t^1..t^4) over L1; returns S(z) in L1[z]
    z = gen(Lz); L = base_ring(Lz)
    f = [-z * qs[1]; [qs[i-1] - z * qs[i] for i in 2:4]; Lz(qs[4])]
    Q = zero_matrix(Lz, 7, 6)
    for j in 1:5
        Q[j, 1] = f[j]; Q[j+1, 2] = f[j]; Q[j+2, 3] = f[j]
        Q[j+1, 4] = f[j] * L(div(60, j + 1)); Q[j+2, 5] = f[j] * L(div(60, j + 1))
        Q[j+2, 6] = f[j] * L(div(420, (j + 1) * (j + 2)))
    end
    M = [(-1)^(j - 1) * det(Q[[r for r in 1:7 if r != j], :]) for j in 1:7]
    a = [L(KC[j]) * M[j] for j in 1:7]; da = [L(j) * a[j+1] for j in 1:6]
    sylv(a, da, 6, 5)
end

function main()
    pr = JSON.parsefile("cq/prep.json")
    Tt = [(Int(t[1]), Int(t[2]), Int(t[3]), parse(BigInt, t[4])) for t in pr["Tt"]]
    C3 = [(Int(t[1]), Int(t[2]), parse(BigInt, t[3])) for t in pr["C3"]]
    DZS = pr["DZS"]; dxE = pr["dxE"]; dF = pr["dF"]
    mkpath("cq")
    for ps in ARGS
        p = parse(Int, ps); K = GF(p); Kx, _ = polynomial_ring(K, "x")
        t0 = time(); xs = elem_type(K)[]; ys = elem_type(K)[]; k0i = 2
        while length(xs) < dF + 21
            k0 = K(k0i); k0i += 1
            cs = [zero(K) for _ in 0:3]
            for (i, j, n) in C3; cs[j+1] += K(n) * k0^i; end
            Cp = Kx(cs); degree(Cp) == 3 || continue
            val = leading_coefficient(Cp)^dxE; good = true
            for (fac, e) in factor(Cp)
                if degree(fac) == 1
                    L = K; x0 = -coeff(fac, 0) * inv(coeff(fac, 1))
                else
                    L, x0 = finite_field(fac, "xx")
                end
                Lz, z = polynomial_ring(L, "z")
                tc = [zero(L) for _ in 0:3]
                for (i, j, m, n) in Tt; tc[m+1] += L(n) * L(k0)^i * x0^j; end
                Tz = Lz(tc)
                if degree(Tz) != 3
                    good = false; break
                end
                kk = L(k0)
                qs = [-kk * x0, kk * x0 + kk + x0, -kk - x0 - 1, one(L)]
                S = Sz(qs, Lz)
                E0 = iszero(S) ? zero(L) : leading_coefficient(Tz)^(DZS - degree(S)) * resultant(Tz, S)
                val *= (L === K ? E0 : K(norm(E0)))^e
            end
            good || continue
            push!(xs, k0); push!(ys, val)
        end
        Fx, _ = polynomial_ring(K, "x")
        P = interpolate(Fx, xs[1:dF+1], ys[1:dF+1])
        ok = all(P(xs[j]) == ys[j] for j in dF+2:length(xs))
        println("cq p=$p: degree $(degree(P)) (bound $dF), 20 extra values consistent: $ok, $(round(time()-t0; digits=1)) s"); flush(stdout)
        @assert ok
        open("cq/F_p$p.txt", "w") do io
            println(io, join([string(lift(ZZ, coeff(P, j))) for j in 0:dF], " "))
        end
    end
end
main()
