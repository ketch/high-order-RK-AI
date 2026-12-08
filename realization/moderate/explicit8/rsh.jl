# julia rsh.jl e openings|all K marksfile seed out.jsonl seconds: zeros of redh.jl (after rsx.jl of ../explicit7)
include("redh.jl")
srt(a, n=6) = join([@sprintf("%.0e", b) for b in sort(a)[1:min(end, n)]], " ")
function main()
    e = parse(Int, ARGS[1]); ops = ARGS[2] == "all" ? collect(1:6) : parse.(Int, split(ARGS[2], ",")); K = parse(Int, ARGS[3]); MK = [parse.(Float64, split(l)[2:end]) for l in eachline(ARGS[4]) if startswith(l, "$K ")]; sd = parse(Int, ARGS[5]); out = ARGS[6]; lim = parse(Float64, ARGS[7]); BLAS.set_num_threads(1); rng = MersenneTwister(sd)
    RZ = parse(Float64, get(ENV, "RZ", "1e-7")); R1 = parse(Float64, get(ENV, "R1", "3e-3")); PAT2, PAT, IT, IT2 = [parse(Int, get(ENV, a, b)) for (a, b) in (("PAT2", "100"), ("PAT", "12"), ("IT", "200"), ("IT2", "1000"))]; ps = [RG(Float64, o, e, K, MK[1]) for o in ops]; best = Float64[]; n2 = 0; nz = 0; t = 0; t0 = time()
    NZ = parse(Int, get(ENV, "NZ", "1000000"))                   # stop after NZ zeros
    while time()-t0 < lim && nz < NZ
        t += 1; P = withmk(rand(rng, ps), rand(rng, MK)); f(z) = eqs(P, z); v, r = lmg(f, start(P, rng); geo=false, it=IT, pat=PAT); if 1e-12 < r < R1; n2 += 1; v, r = lmg(f, v; it=IT2, pat=PAT2, la=1e-3, geo=false); end; push!(best, r)
        if r < RZ
            nz += 1; D = eqs(P, v; detail=true); sv = svdvals(ForwardDiff.jacobian(f, v)); rk = count(sv .> 1e-9*sv[1]); @printf("zero t %d op %d r %.0e rank %d sv %.0e d %.4f a %.4f x %s; %s; sizes %s; %.0f s\n", t, P.p.op, r, rk, sv[rk]/sv[1], D.d, D.m[1], round.(D.x[2:end], digits=4), join(["$a $(round(b, digits=4))" for (a, b) in zip(names(P), v) if a[1] == 'y' || a == "rho"], " "), join([@sprintf("%.0e", z) for z in D.sizes], " "), time()-t0); flush(stdout)
            open(out, "a") do h; println(h, "{\"op\":$(P.p.op),\"e\":$e,\"K\":$K,\"I\":$(P.p.I),\"mk\":$(P.p.mk),\"v\":$(collect(v))}"); end
        end
        t % 200 == 0 && (@printf("%d starts, second round %d, zeros %d, best %s, %.0f s\n", t, n2, nz, srt(best, 8), time()-t0); flush(stdout))
    end
    @printf("end: %d starts, second round %d, zeros %d, best %s\n", t, n2, nz, srt(best, 8))
end
main()
