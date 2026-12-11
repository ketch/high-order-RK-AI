# Step B: values of N(D0) = Norm(tau) / Norm(tau - lam) over the fibre algebra F_p[T]/C(D0,T)
# usage: julia sample.jl p curvefile nsamples seed outfile [lam]
include(joinpath(@__DIR__, "iacore.jl"))
using Random

p = parse(Int, ARGS[1]); curvef = ARGS[2]; ns = parse(Int, ARGS[3]); seed = parse(Int, ARGS[4]); outf = ARGS[5]
lamv = length(ARGS) >= 6 ? parse(Int, ARGS[6]) : 12345
F = Nemo.Native.GF(p)
U, Tg = polynomial_ring(F, "T")
UD, Dg = polynomial_ring(F, "D")
# load curve: lines "i j coeff" for D^i T^j
Cj = [zero(UD) for _ in 0:18]
for ln in eachline(curvef)
    i, j, cf = split(ln)
    Cj[parse(Int, j)+1] += F(parse(BigInt, cf)) * Dg^parse(Int, i)
end
md = moment_data()
rng = MersenneTwister(seed)
cnt = Dict{String,Int}()
bump(k) = (cnt[k] = get(cnt, k, 0) + 1)
t0 = time()
open(outf, "w") do io
    got = 0
    seen = Set{Int}()
    while got < ns
        d0 = rand(rng, 2:p-1)
        d0 in seen && continue
        push!(seen, d0)
        D0 = F(d0)
        C0 = sum(evaluate(Cj[j+1], D0) * Tg^j for j in 0:18)
        if degree(C0) != 18
            bump("degree drop"); continue
        end
        if degree(gcd(C0, derivative(C0))) > 0
            bump("not squarefree"); continue
        end
        A, pr = residue_ring(U, C0)
        Tv = pr(Tg); Dv = A(D0)
        local tau, okall
        try
            s, be, n = ia_source(Dv, Tv)
            P, Q = scale_polys(Dv, Tv, s, be, n, md)
            c = common_root(P, Q)
            if !(iszero(pevalv(P, c)) && iszero(pevalv(Q, c)))
                bump("scale root check failed"); continue
            end
            f = f_from(c, n, md)
            y = 1 - c * Dv; z = 1 - c * Tv
            u, E = local_identity_residual(f, s, be, y, z)
            if !all(iszero, E)
                bump("local identity FAILED"); continue
            end
            op = opposite(f, u)
            if !op.memb
                bump("membership FAILED"); continue
            end
            tau = op.tau
        catch e
            bump("non-unit: " * first(sprint(showerror, e), 40)); continue
        end
        tl = lift(tau); tl2 = lift(tau - A(lamv))
        lc = leading_coefficient(C0)
        n1 = resultant(C0, tl) * inv(lc)^degree(tl)
        n2 = resultant(C0, tl2) * inv(lc)^degree(tl2)
        if iszero(n2)
            bump("norm(tau-lam)=0"); continue
        end
        println(io, d0, " ", lift(ZZ, n1 * inv(n2)))
        got += 1
        if got % 500 == 0
            println("samples ", got, " time ", round(time() - t0, digits = 1)); flush(stdout)
        end
    end
end
println("done ", ns, " samples in ", round(time() - t0, digits = 1), " s; skipped: ", cnt)
