# Q18, compact curves: degree-one place test for every irreducible factor of R2 (r2/chart<i>/factors.txt).
#   julia cplace.jl i [first last]
# [P] Let g be an irreducible factor of R2. If some solution of type (i) (a point (k,u) of the compact curve with
# shape f(k,u) != 0, NOTES.md Section 4) had its k-coordinate a root of g, then by conjugation one would exist over
# any prescribed root of g. Take p not dividing lc(g) and a simple root k0 of g mod p; Hensel gives a p-adic root
# kappa reducing to k0. If lc_u C(k0) != 0, every u over kappa is integral and reduces to a root u0 of C(k0, .). The
# shape f(kappa,u) and the normal Mt(kappa,u) (exact integer polynomials) reduce to f(k0,u0), Mt(k0,u0); a solution
# has S = 0, so only residue roots with S(k0,u0) = 0 can carry one; br2_test excludes such a residue point when the
# residue shape and normal are nonzero, Mt_1, Mt_7 are units there, and every residue repeated unit scale fails all
# eight opposite prefixes. Degenerate residue points (zero shape, rank loss, Mt_1 or Mt_7 = 0) are reported; another
# place is then tried.
using Nemo, JSON
include("br2.jl"); include("util.jl")

function sylv(F, G, m, n)
    L = parent(F[1]); N = m + n; S = zero_matrix(L, N, N)
    for r in 1:n, j in 0:m; S[r, r+j] = F[m-j+1]; end
    for r in 1:m, j in 0:n; S[n+r, r+j] = G[n-j+1]; end
    det(S)
end
function Sres(Mv)
    L = parent(Mv[1])
    a = [L(KC[j]) * Mv[j] for j in 1:7]; da = [L(j) * a[j+1] for j in 1:6]
    sylv(a, da, 6, 5)
end

function main()
    i = parse(Int, ARGS[1])
    d = JSON.parsefile("specs/chart$i.json"); f = [QP(x) for x in d["f"]]; C = QP(d["C"])
    Mt = [QP(x) for x in JSON.parsefile("r2/chart$(i)_Mt.json")]
    facs = [split(l) for l in readlines("r2/chart$i/factors.txt")]
    rng = length(ARGS) >= 3 ? (parse(Int, ARGS[2]):parse(Int, ARGS[3])) : (1:length(facs))
    plist = [p for p in 1000000007:2:1000300000 if is_prime(ZZ(p))]
    nC = qdegs(C)[2]
    for fi in rng
        e = parse(Int, facs[fi][1]); dg = parse(Int, facs[fi][2])
        dg == 0 && continue
        cs = [ZZ(parse(BigInt, s)) for s in facs[fi][3:end]]
        lab = dg <= 3 ? string(polynomial_ring(ZZ, "k")[1](cs)) : "degree $dg"
        t0 = time(); verdict = nothing; attempts = []
        for p in plist
            length(attempts) >= 8 && break
            K = GF(p); Kx, _ = polynomial_ring(K, "x")
            gp = Kx([K(c) for c in cs]); degree(gp) == dg || continue
            dgp = derivative(gp)
            rts = [r for (L, r, m) in roots_closure(gp) if L === K && !iszero(dgp(r))]
            isempty(rts) && continue
            k0 = rts[1]
            Cu = [zero(K) for _ in 0:nC]
            for (a, b, n, dd) in C.t; Cu[b+1] += qcoef(K, n, dd) * k0^a; end
            Cp = Kx(Cu); degree(Cp) == nC || continue
            probs = []; nz = 0
            for (L, u0, m) in roots_closure(Cp)
                Mv = [qeval(x, L(k0), u0) for x in Mt]
                rk0 = all(iszero, Mv)
                if !rk0 && !iszero(Sres(Mv))
                    continue
                end
                nz += 1
                fv = [qeval(x, L(k0), u0) for x in f]
                r = br2_test(fv; M=Mv)
                r[1] == :excluded || push!(probs, (degree(L), m, r[1], length(r) > 1 ? r[2] : nothing))
            end
            push!(attempts, (p, k0, nz, probs))
            if isempty(probs)
                verdict = (:excluded, p, k0, nz); break
            end
        end
        if verdict === nothing
            println("factor $fi ($lab, multiplicity $e): NOT EXCLUDED at the places tried: ", attempts)
        else
            println("factor $fi ($lab, multiplicity $e): excluded at (p, k0) = ($(verdict[2]), $(verdict[3])); residue points with S = 0: $(verdict[4]); ",
                    "earlier places: $(length(attempts) - 1) ($(round(time()-t0; digits=1)) s)")
        end
        flush(stdout)
    end
end
main()
