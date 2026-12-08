# julia rsk.jl WORD openings|all K marksfile seed out.jsonl seconds: zeros of redk.jl, the groups of equations solved one after the other (chain; n; W_(m-2); ..; W_2; psi_1 J J; psi_0 J)
# A failed group is tried again from other points of the solution set of the earlier groups (random step in the tangent space, then correction). A zero with complex nodes in a block E is moved until they are real.
# Environment: TRY (tries for the second group, doubled for each further one), STEP, PAT, RA (a group counts as solved), NZ (stop after NZ zeros)
include("redk.jl")
srt(a, n=6) = join([@sprintf("%.0e", b) for b in sort(a)[1:min(end, n)]], " ")
first_eqs(P, n) = z -> eqs(P, z)[1:n]
"is z (with residual norm r) a regular zero of f? r < ra, and the least-norm Newton step in the scaled variables is shorter than 1e-3. A small residual alone also accepts degenerate points (NOTES.md, Section 6)"
function isz(f, z, r, ra); (r < ra && maximum(abs, z) < 30) || return false; M = ForwardDiff.jacobian(f, z)*Diagonal(max.(.2, abs.(z))); all(isfinite, M) || return false; F = svd(M); norm((F.U'*f(z)) ./ F.S) < 1e-3; end
"random step of length h (in the scaled variables) tangential to f = 0, then correction"
function move(f, v, h, rng, ra)
    for _ in 1:6
        w = max.(.2, abs.(v)); M = ForwardDiff.jacobian(f, v)*Diagonal(w); n = size(M, 1); V = svd(M; full=true).V[:, n+1:end]; s = V*randn(rng, size(V, 2)); u, r = lmg(f, v .+ h .* w .* s ./ maximum(abs, s); it=30, pat=5, la=1e-4, geo=false, tol=1e-11); isz(f, u, r, ra) && return u; h /= 2
    end
    v
end
function main()
    wd = ARGS[1]; e = layout(wd)[1]; ops = ARGS[2] == "all" ? collect(1:6) : parse.(Int, split(ARGS[2], ",")); K = parse(Int, ARGS[3]); MK = [parse.(Float64, split(l)[2:end]) for l in eachline(ARGS[4]) if startswith(l, "$K ")]; sd = parse(Int, ARGS[5]); out = ARGS[6]; lim = parse(Float64, ARGS[7]); BLAS.set_num_threads(1); rng = MersenneTwister(sd)
    en(a, b) = parse(Float64, get(ENV, a, b)); TRY = Int(en("TRY", "10")); STEP = en("STEP", ".3"); PAT = Int(en("PAT", "12")); RA = en("RA", "1e-6"); NZ = Int(en("NZ", "1000000")); ps = [RK(Float64, o, wd, K, MK[1]) for o in ops]; G = groups(ps[1]); nG = length(G); ok = zeros(Int, nG); tries = zeros(Int, nG); best = [Float64[] for _ in 1:nG]; nz = 0; t = 0; t0 = time(); tp = t0
    println("word $wd e $e K $K I $(ps[1].p.I) unknowns $(length(start(ps[1], rng))) ($(length(start(ps[1], rng))-length(ps[1].hom)) visible), groups end at ", G); flush(stdout)
    while time()-t0 < lim && nz < NZ
        t += 1; P = withmk(rand(rng, ps), rand(rng, MK)); v = start(P, rng); done = true
        for j in 1:nG
            fj = first_eqs(P, G[j]); f0 = first_eqs(P, G[max(j-1, 1)]); hit = false
            for q in 1:(j == 1 ? 1 : TRY*2^(j-2))
                u = try; q == 1 ? v : move(f0, v, STEP*rand(rng), rng, RA); catch x; x isa ERRS ? v : rethrow(); end; tries[j] += 1; q > 1 && (v = u); z, r = lmg(fj, u; it=300, pat=PAT, geo=false, tol=1e-11); push!(best[j], r); if isz(fj, z, r, RA); v = z; hit = true; break; end
            end
            hit || (done = false; break); ok[j] += 1
        end
        if done
            fa = first_eqs(P, G[end]); bad(u) = maximum(abs.(imag.(enodes(P, eqs(P, u; detail=true)))); init=0.0); for _ in 1:200; bad(v) == 0 && break; u = try; move(fa, v, .2, rng, RA); catch x; x isa ERRS ? v : rethrow(); end; bad(u) <= bad(v)*1.02 && (v = u); end; cx = bad(v) > 0; nz += !cx; r = norm(fa(v)); D = eqs(P, v; detail=true); sv = svdvals(ForwardDiff.jacobian(fa, v)); cx && println("complex nodes, not stored:"); @printf("zero t %d op %d r %.0e sv %.0e %.0e d %.4f a %.4f x %s; %s; sizes %s; special nodes %s; %.0f s\n", t, P.p.op, r, sv[1], sv[end], D.d, D.m[1], round.(D.x[2:end], digits=4), join(["$a $(round(b, digits=4))" for (a, b) in zip(names(P), v) if a[1] == 'y' || a == "rho"], " "), join([@sprintf("%.0e", z) for z in D.sizes], " "), round.(enodes(P, D), digits=4), time()-t0); flush(stdout)
            cx || open(out, "a") do h; println(h, "{\"op\":$(P.p.op),\"w\":\"$wd\",\"e\":$e,\"K\":$K,\"I\":$(P.p.I),\"mk\":$(P.p.mk),\"v\":$(collect(v))}"); end
        end
        if time()-tp > 30; tp = time(); println("$t starts, groups solved $ok, tries $tries, zeros $nz, best of the groups ", join([isempty(b) ? "-" : srt(b, 2) for b in best], " | "), ", $(round(Int, time()-t0)) s"); flush(stdout); end
    end
    println("end: $t starts, groups solved $ok, tries $tries, zeros $nz")
end
main()
