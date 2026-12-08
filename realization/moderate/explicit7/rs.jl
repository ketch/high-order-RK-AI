# julia rs.jl openings|all K marksfile seed out.jsonl seconds: search for zeros of the reduced equations of red.jl (e = 10, R0 = 24)
include("red.jl")
srt(a, n=6) = join([@sprintf("%.0e", b) for b in sort(a)[1:min(end, n)]], " ")
function main()
    ops = ARGS[1] == "all" ? collect(1:6) : parse.(Int, split(ARGS[1], ",")); K = parse(Int, ARGS[2]); MK = [parse.(Float64, split(l)[2:end]) for l in eachline(ARGS[3]) if startswith(l, "$K ")]; sd = parse(Int, ARGS[4]); out = ARGS[5]; lim = parse(Float64, ARGS[6]); BLAS.set_num_threads(1); rng = MersenneTwister(sd)
    IT, PAT, PAT2 = [parse(Int, get(ENV, a, b)) for (a, b) in (("IT", "200"), ("PAT", "12"), ("PAT2", "100"))]; R1 = parse(Float64, get(ENV, "R1", "3e-3")); ps = [R60(Float64, o, K, MK[1]) for o in ops]; t0 = time(); best = Float64[]; n2 = 0; nz = 0; t = 0
    while time()-t0 < lim
        t += 1; P = withmk(rand(rng, ps), rand(rng, MK)); f(z) = eqs(P, z); v, r = lmg(f, start(P, rng); it=IT, pat=PAT, geo=false); if 1e-12 < r < R1; n2 += 1; v, r = lmg(f, v; it=1000, pat=PAT2, la=1e-3, geo=false); end; push!(best, r)
        if r < 1e-10
            nz += 1; D = eqs(P, v; detail=true); sv = svdvals(ForwardDiff.jacobian(f, v)); rk = count(sv .> 1e-9*sv[1]); @printf("zero t %d op %d r %.0e rank %d sv %.0e d %.4f a %.4f x %s c %s rho %.4f y2 %.4f sizes %s; %.0f s\n", t, P.op, r, rk, sv[rk]/sv[1], D.d, D.m[1], round.(D.x[2:end], digits=4), round.(unit(v[P.I+2:P.I+4]), digits=4), D.rho, D.y2, srt([D.n3, D.nn, D.n2, D.nq, D.ng], 5), time()-t0); flush(stdout)
            open(out, "a") do h; println(h, "{\"op\":$(P.op),\"e\":10,\"K\":$K,\"I\":$(P.I),\"mk\":$(P.mk),\"v\":$(collect(v))}"); end
        end
        t % 500 == 0 && (@printf("%d starts, second round %d, zeros %d, best %s, %.0f s\n", t, n2, nz, srt(best, 8), time()-t0); flush(stdout))
    end
    @printf("end: %d starts, second round %d, zeros %d, best %s\n", t, n2, nz, srt(best, 8))
end
main()
