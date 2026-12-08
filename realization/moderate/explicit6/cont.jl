# Continuation of a second part with a tight top level from one first part to another one, also to larger K (NOTES.md, Section 4).
# The equations contain the first part only in the weight pi(t) (t-x_(w+1))..: a further mark or a further chain node (index > w) is a factor 1 - rho t, and rho = 0 is the old problem.
# julia cont.jl in.jsonl line K marksfile seed out.jsonl seconds [ntries]     in.jsonl: format of sp5.jl; K, marksfile: new first part
include("sp8.jl")
l = readlines(ARGS[1])[parse(Int, ARGS[2])]; num(k) = parse(Int, match(Regex("\"$k\":(-?\\d+)"), l)[1]); arr(k, T) = parse.(T, split(match(Regex("\"$k\":\\[([^\\]]*)\\]"), l)[1], ","))
const K1 = parse(Int, ARGS[3]); const MK1 = [parse.(Float64, split(a)[2:end]) for a in eachline(ARGS[4]) if startswith(a, "$K1 ")]
# The equations are dependent on the solution set (rank rk0 < number of equations); off it their Jacobian has further small singular values, which must not be inverted: exactly rk0 + (number of targets) are used.
# When the path stalls, the point is moved inside the solution set for the present value of la (random tangent directions; kept if the condition improves).
function correct(g, u, n; tol=1e-8, smax=.3, steps=8)
    r = safe(g, u); for k in 1:steps
        r === nothing && return u, false; M = try ForwardDiff.jacobian(g, u) catch e; e isa ERRS ? nothing : rethrow() end; (M === nothing || !all(isfinite, M)) && return u, false; w = max.(.2, abs.(u)); F = svd(M*Diagonal(w)); s = -w .* (F.V[:, 1:n]*((F.U[:, 1:n]'*r) ./ F.S[1:n])); maximum(abs.(s ./ w)) > smax && return u, false
        u = u+s; r = safe(g, u); r !== nothing && norm(r) < tol && return u, true
    end; u, false
end
"smallest used singular value (relative), distances of nodes, size"
function quality(p, g, u, n); M = ForwardDiff.jacobian(g, u); w = max.(.2, abs.(u)); F = svd(M*Diagonal(w); full=true); D = eqs(p, u; detail=true); a = admis(D); log10(F.S[n]/F.S[1]) + .3*log10(min(a[1], a[2], .01)) - .5*log10(1+sum(abs2, u)/length(u)), F.V[:, n+1:end], w; end
"random walk inside the solution set that improves the quality; the step length adapts"
function improve(p, g, v, n, rng, tries; st=.1)
    q0, N, w = quality(p, g, v, n); qa = q0; acc = 0; size(N, 2) == 0 && return v, qa, q0, acc
    for k in 1:tries
        d = N*randn(rng, size(N, 2)); u, ok = correct(g, v .+ (st*(.3+rand(rng))/maximum(abs, d)) .* w .* d, n; tol=1e-9); better = false
        if ok; q1, N1, w1 = quality(p, g, u, n); if q1 > q0; v, q0, N, w = u, q1, N1, w1; better = true; acc += 1; end; end; st = clamp(better ? 1.5st : .85st, 1e-4, .4)
    end
    v, qa, q0, acc
end
function path(p, v, tg, rk0, rng; maxit=3000, esc=40)     # tg(la, v): values that the last components of v (marks, rho) should have
    la = 0.0; h = .02; it = 0; n = rk0+length(tg(0.0, v)); ne = 0
    while la < 1 && it < maxit
        l1 = min(1, la+h); u, ok = correct(z -> [eqs(p, z); tg(l1, z)], v, n); it += 1
        if ok; v = u; la = l1; h = min(.1, 1.6h); elseif h > 1e-3; h /= 3
        else; ne += 1; ne > esc && break; v, qa, qb, acc = improve(p, z -> [eqs(p, z); tg(la, z)], v, n, rng, 40); it += 40; acc == 0 && break; h = .01
        end
    end
    v, la, it, ne
end
function main()
    BLAS.set_num_threads(1); q, e, K, I, nW = num.(["q", "e", "K", "I", "nW"]); ords = arr("ords", Int); v0 = arr("v", Float64); mk = arr("mk", Float64); rng = MersenneTwister(parse(Int, ARGS[5])); out = ARGS[6]; lim = parse(Float64, ARGS[7]); nt = length(ARGS) > 7 ? parse(Int, ARGS[8]) : 1000
    p = SP(Float64, q, e, K, ords, nW, mk); v0, r = lm(z -> eqs(p, z), v0; it=50); D = eqs(p, v0; detail=true); nm = length(mk); n0 = nun(p); t0 = time(); ok = 0
    sv = svdvals(ForwardDiff.jacobian(z -> eqs(p, z), v0)); @printf("start: K %d e %d I %d w %d residual %.0e, rank %d, next singular value %.0e\n", K, e, I, D.w, r, count(sv .> 1e-9*sv[1]), count(sv .> 1e-9*sv[1]) < length(sv) ? sv[count(sv .> 1e-9*sv[1])+1] : 0.0); flush(stdout)
    rk0 = count(sv .> 1e-9*sv[1])
    for k in 1:4; v0, qa, qb, acc = improve(p, z -> eqs(p, z), v0, rk0, rng, 150); D = eqs(p, v0; detail=true); @printf("base point: quality %.2f to %.2f, %d steps, d %.3f a %.3f x %s s %s size %.1f; %.0f s\n", qa, qb, acc, D.d, D.m[1], round.(D.x, digits=3), round.([z[2] for z in D.info], digits=3), maximum(abs, v0), time()-t0); flush(stdout); end
    for t in 1:nt
        (time()-t0 > lim || ok >= STOPN) && break
        t > 1 && (v0 = improve(p, z -> eqs(p, z), v0, rk0, rng, 30)[1])
        m1 = rand(rng, MK1); n1 = length(m1); I1 = K1-n1; o = t <= length(MK1) ? (m1 = MK1[t]; s = sortperm(m1); c = [s[clamp(round(Int, (k-.5)/nm*n1+.5), 1, n1)] for k in 1:nm]; length(unique(c)) == nm ? vcat(c[sortperm(sortperm(mk))], setdiff(1:n1, c)) : randperm(rng, n1)) : randperm(rng, n1)
        ex = n1-nm; ch = I1-I; @assert ex >= 0 && ch >= 0; x8 = [-.2+1.5rand(rng) for _ in 1:ch]
        tg(la, z) = vcat(z[n0+1:n0+nm] .- (mk .+ la .* (m1[o[1:nm]] .- mk)), eltype(z)[z[n0+nm+k]*z[2]*m1[o[nm+k]] - la for k in 1:ex], eltype(z)[z[n0+nm+ex+k]*(1-z[1]*x8[k]) - la for k in 1:ch])
        v, la, it, ne = path(p, [v0; mk; zeros(ex+ch)], tg, rk0, rng); @printf("%d order of marks %s: reached %.4f, %d steps, %d moves, %.0f s", t, o, la, it, ne, time()-t0)
        if la == 1
            P = SP(Float64, q, e, K1, ords, nW, m1); z = [v[1:2+I]; x8; v[3+I:n0]]; z, r = lm(y -> eqs(P, y), z; it=50); D = eqs(P, z; detail=true); g = r < 1e-10 && isgood(D); a = admis(D); sv = svdvals(ForwardDiff.jacobian(y -> eqs(P, y), z)); ok += g
            @printf("  r %.0e dist %.1e %.1e rank %d sv %.0e %.0e size %.1f %s d %.4f a %.4f chain %s", r, a..., count(sv .> 1e-9*sv[1]), sv[1], sv[min(count(sv .> 1e-9*sv[1]), end)], maximum(abs, z), g ? "GOOD" : "-", D.d, D.m[1], round.(D.x, digits=3))
            g && open(out, "a") do h; println(h, "{\"q\":$q,\"e\":$e,\"K\":$K1,\"I\":$I1,\"nW\":$nW,\"ords\":[$(join(ords, ","))],\"mk\":$(P.mk),\"v\":$(collect(z)),\"dist\":$(a[1])}"); end
        end
        println(); flush(stdout)
    end
    println("end: good $ok")
end
main()
