# Q18, compact curves: R2(k) = Res_u^(7,DU)(C, S) modulo primes (definitions in r2prep.jl), by DR+1 values and
# interpolation, 20 further values compared. R2(k0) = lc_u C(k0)^DU * prod over the roots u_i of C(k0, .) of
# S(k0, u_i) (field norms over the residue extensions). S(k0,u) is the formal (6,5) Sylvester determinant.
#   julia r2mod.jl i p1 p2 ...   -> r2/chart<i>/R_p<p>.txt (coefficients 0..DR)
using Nemo, JSON
include("br2.jl"); include("util.jl")

function sylv(F::Vector, G::Vector, m::Int, n::Int)   # coefficient vectors (constant first), formal degrees m, n
    L = parent(F[1]); N = m + n
    S = zero_matrix(L, N, N)
    for r in 1:n, j in 0:m
        S[r, r+j] = F[m-j+1]           # rows of F (leading coefficient first)
    end
    for r in 1:m, j in 0:n
        S[n+r, r+j] = G[n-j+1]
    end
    det(S)
end

function Sval(fv, ck)    # fv: shape over L; ck: value of the content (nonzero, in L)
    L = parent(fv[1])
    M = signedM(fv)
    a = [L(KC[j]) * M[j] * L(1512000) * inv(ck) for j in 1:7]   # coefficients of Phi~ (c^0..c^6)
    da = [L(j) * a[j+1] for j in 1:6]                              # Phi~' (c^0..c^5)
    sylv(a, da, 6, 5)
end

function main()
    i = parse(Int, ARGS[1])
    d = JSON.parsefile("specs/chart$i.json"); f = [QP(x) for x in d["f"]]; C = QP(d["C"])
    pr = JSON.parsefile("r2/chart$(i)_prep.json")
    DU = pr["DU"]; DR = pr["DR"]; contk = [parse(BigInt, s) for s in pr["contk"]]
    mkpath("r2/chart$i")
    for ps in ARGS[2:end]
        p = parse(Int, ps); K = GF(p); Ku, _ = polynomial_ring(K, "u")
        t0 = time(); xs = elem_type(K)[]; ys = elem_type(K)[]; k0i = 2
        while length(xs) < DR + 21
            k0 = K(k0i); k0i += 1
            ck = sum(K(contk[e+1]) * k0^e for e in 0:length(contk)-1)
            iszero(ck) && continue
            cs = [zero(K) for _ in 0:qdegs(C)[2]]
            for (a, b, n, dd) in C.t; cs[b+1] += qcoef(K, n, dd) * k0^a; end
            Cp = Ku(cs)
            degree(Cp) == qdegs(C)[2] || continue
            val = leading_coefficient(Cp)^DU
            for (fac, e) in factor(Cp)
                if degree(fac) == 1
                    L = K; u0 = -coeff(fac, 0) * inv(coeff(fac, 1))
                else
                    L, u0 = finite_field(fac, "be")
                end
                fv = [qeval(x, L(k0), u0) for x in f]
                s = Sval(fv, L(ck))
                val *= (L === K ? s : K(norm(s)))^e
            end
            push!(xs, k0); push!(ys, val)
        end
        Fx, _ = polynomial_ring(K, "x")
        P = interpolate(Fx, xs[1:DR+1], ys[1:DR+1])
        ok = all(P(xs[j]) == ys[j] for j in DR+2:length(xs))
        println("chart $i p=$p: degree $(degree(P)) (bound $DR), 20 extra values consistent: $ok, $(round(time()-t0; digits=1)) s")
        flush(stdout)
        @assert ok
        open("r2/chart$i/R_p$p.txt", "w") do io
            println(io, join([string(lift(ZZ, coeff(P, j))) for j in 0:DR], " "))
        end
    end
end
main()
