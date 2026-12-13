# Q18, common-quartic component: degree-one place test for every irreducible factor of F (cq/factors.txt).
#   julia cqplace.jl [first last]
# [P] As in cplace.jl, with the chain k -> x (root of C3(k0, .), full degree 3) -> z (root of Tt(k0,x0, .), full
# degree 3): every characteristic-zero solution over a root of the factor reduces to residue (k0,x0,z0) with
# S(k0,x0,z0) = 0; the residue shape (t - z0) q*(k0,x0) is the reduction of the projective shape (f_5 = 1);
# br2_test decides each such residue point.
using Nemo, JSON
include("br2.jl")

function main()
    pr = JSON.parsefile("cq/prep.json")
    Tt = [(Int(t[1]), Int(t[2]), Int(t[3]), parse(BigInt, t[4])) for t in pr["Tt"]]
    C3 = [(Int(t[1]), Int(t[2]), parse(BigInt, t[3])) for t in pr["C3"]]
    facs = [split(l) for l in readlines("cq/factors.txt")]
    rng = length(ARGS) >= 2 ? (parse(Int, ARGS[1]):parse(Int, ARGS[2])) : (1:length(facs))
    plist = [p for p in 1000000007:2:1000300000 if is_prime(ZZ(p))]
    for fi in rng
        e = parse(Int, facs[fi][1]); dg = parse(Int, facs[fi][2]); dg == 0 && continue
        cs = [ZZ(parse(BigInt, s)) for s in facs[fi][3:end]]
        lab = dg <= 3 ? string(polynomial_ring(ZZ, "k")[1](cs)) : "degree $dg"
        verdict = nothing; attempts = []
        for p in plist
            length(attempts) >= 8 && break
            K = GF(p); Kx, _ = polynomial_ring(K, "x")
            gp = Kx([K(c) for c in cs]); degree(gp) == dg || continue
            rts = [r for (L, r, m) in roots_closure(gp) if L === K && !iszero(derivative(gp)(r))]
            isempty(rts) && continue
            k0 = rts[1]
            ccs = [zero(K) for _ in 0:3]
            for (i, j, n) in C3; ccs[j+1] += K(n) * k0^i; end
            Cp = Kx(ccs); degree(Cp) == 3 || continue
            probs = []; nS = 0; okz = true
            for (L1, x0, m1) in roots_closure(Cp)
                Lz, _ = polynomial_ring(L1, "z"; cached=false)
                tc = [zero(L1) for _ in 0:3]
                for (i, j, mm, n) in Tt; tc[mm+1] += L1(n) * L1(k0)^i * x0^j; end
                Tz = Lz(tc)
                degree(Tz) == 3 || (okz = false; break)
                kk = L1(k0); qs = [-kk * x0, kk * x0 + kk + x0, -kk - x0 - 1, one(L1)]
                for (L2, z0, m2) in roots_closure(Tz)
                    q2 = [L2(y) for y in qs]
                    f = [-z0 * q2[1]; [q2[i-1] - z0 * q2[i] for i in 2:4]; q2[4]]
                    M = signedM(f)
                    a = [L2(KC[j]) * M[j] for j in 1:7]
                    Kc, c = polynomial_ring(L2, "c"; cached=false)
                    Phi = sum(a[j] * c^(j - 1) for j in 1:7)
                    # S = 0 at the residue iff the formal (6,5) resultant vanishes: common root in P^1 or M_7 = 0
                    Sres_zero = iszero(M[7]) || degree(gcd(Phi, derivative(Phi))) > 0 || all(iszero, M)
                    Sres_zero || continue
                    nS += 1
                    r = br2_test(f; M=M)
                    r[1] == :excluded || push!(probs, (degree(L2), m1, m2, r[1], length(r) > 1 ? r[2] : nothing))
                end
            end
            okz || continue
            push!(attempts, (p, k0, nS, probs))
            if isempty(probs); verdict = (p, k0, nS); break; end
        end
        if verdict === nothing
            println("factor $fi ($lab, multiplicity $e): NOT EXCLUDED at the places tried: ", attempts)
        else
            println("factor $fi ($lab, multiplicity $e): excluded at (p, k0) = ($(verdict[1]), $(verdict[2])); residue points with S = 0: $(verdict[3]); earlier places $(length(attempts) - 1)")
        end
        flush(stdout)
    end
end
main()
