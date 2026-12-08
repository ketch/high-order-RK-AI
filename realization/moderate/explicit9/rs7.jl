# julia rs7.jl openings|all marksfile seed out.jsonl seconds: zeros of red7.jl (order 23 with 60 stages, K = 10)
# Residuals in double-double (dd.jl) after a first short iteration. Environment: FM=1: free marks (test of the solver); PAT, GEO; NZ: stop after NZ zeros; R0, R1: points with a larger residual are not iterated further with the next patience
include("red7.jl"); include("dd.jl")
srt(a, n=8) = join([@sprintf("%.0e", b) for b in sort(a)[1:min(end, n)]], " ")
"length of the least-norm Newton step in the scaled variables, singular values"
function step7(f, g, z); M = ForwardDiff.jacobian(f, z)*Diagonal(max.(.2, abs.(z))); all(isfinite, M) || return Inf, [0.0]; F = svd(M); norm((F.U'*g(z)) ./ F.S), F.S; end
"the original conditions at a zero, relative: n, zn kill JS6, zn = n(s.) on S6, n, zn, z^2 n kill h, n in T(4), W_2 kills J and s-y_2 on <J F, h>"
function chk7(P, D)
    c = P.p.c; i = 1:11; JM = c.JM[i, i]; TM = c.TM[i, i]; S = D.S6; n, z = D.L[1][3], D.L[1][4]; U = hcat(S[:, 1:2], D.h); z2 = TM'*z; q(a, b) = norm(a)/norm(b)
    maximum([q(n'*JM*S, n'*S), q(z'*JM*S, z'*S), q((z'-n'*TM)*S, z'*S), abs(dot(n, D.h))/norm(n'*S), abs(dot(z, D.h))/norm(z'*S), abs(dot(z2, D.h))/norm(z2'*S), q(D.W2'*JM*U, D.W2'*U), q(D.W2'*(TM*U .- D.y2 .* U), D.W2'*U)])
end
function main()
    ops = ARGS[1] == "all" ? collect(1:6) : parse.(Int, split(ARGS[1], ",")); K = 10; MK = [parse.(Float64, split(l)[2:end]) for l in eachline(ARGS[2]) if startswith(l, "$K ")]; sd = parse(Int, ARGS[3]); out = ARGS[4]; lim = parse(Float64, ARGS[5]); BLAS.set_num_threads(1); rng = MersenneTwister(sd)
    en(a, b) = parse(Float64, get(ENV, a, b)); fm = en("FM", "0") == 1; PAT = Int(en("PAT", "12")); geo = en("GEO", "0") == 1; NZ = en("NZ", "1e9"); R1 = en("R1", "1e-5"); R0 = en("R0", "1e-2"); ps = [R7(Float64, o, K, MK[1]; fm=fm) for o in ops]; qs = Dict(o => R7(DD, o, K, DD.(MK[1]); fm=fm) for o in ops); nz = 0; t = 0; t0 = time(); tp = t0; best = Float64[]; deg = 0
    println("openings $ops, $(length(MK)) sets of marks, unknowns $(length(start(ps[1], rng)))"); flush(stdout)
    while time()-t0 < lim && nz < NZ
        t += 1; P = withmk(rand(rng, ps), rand(rng, MK)); Q = withmk(qs[P.p.op], DD.(P.p.mk)); f = z -> eqs(P, z); g = ddres(z -> eqs(Q, z)); v, r = lmg(f, start(P, rng); it=60, pat=3, geo=geo, tol=1e-9); r < R0 && ((v, r) = lmd(f, g, v; it=300, pat=PAT))
        1e-12 < r < R1 && ((v, r) = lmd(f, g, v; it=600, pat=80)); isfinite(r) && push!(best, r); length(best) > 200 && (best = sort(best)[1:8])
        if r < 1e-10
            h, s = step7(f, g, v)
            if h < 1e-4 && maximum(abs, v) < 30
                nz += 1; D = eqs(P, v; detail=true); @printf("zero t %d op %d mk %.3f r %.0e step %.0e sv %.0e %.0e d %.4f a %.4f x %s y2 %.4f rho %.4f sizes %s; conditions %.0e; %.0f s\n", t, P.p.op, P.p.mk[1], r, h, s[1], s[end], D.d, D.m[1], round.(D.x[2:end], digits=4), D.y2, D.rho, join([@sprintf("%.0e", z) for z in D.sizes], " "), chk7(P, D), time()-t0); flush(stdout)
                open(out, "a") do g; println(g, "{\"op\":$(P.p.op),\"e\":10,\"K\":$K,\"I\":$(P.p.I),\"mk\":$(D.m[2:end] ./ D.m[1]),\"v\":$(collect(v[1:2+P.p.I]))}"); end
            else; deg += 1; end
        end
        if time()-tp > 30; tp = time(); println("$t starts, zeros $nz, degenerate $deg, best ", srt(best), ", $(round(Int, time()-t0)) s"); flush(stdout); end
    end
    println("end: $t starts, zeros $nz, degenerate $deg, best ", srt(best))
end
main()
