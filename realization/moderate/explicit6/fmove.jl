# Moves a first part with quadratic conditions (fpq.jl) to prescribed marks, for which a second part is known; continuation as in cont.jl.
# julia fmove.jl in.jsonl line marksfile out.jsonl seconds seed       marksfile: lines "K m1 .. mw"; all orderings of the marks are tried in random order, the last one is the zero of Ju. Output: format of fpq.jl with "last" = the last mark
include("fp6.jl")
l = readlines(ARGS[1])[parse(Int, ARGS[2])]; num(k) = parse(Int, match(Regex("\"$k\":(-?\\d+)"), l)[1]); arr(k, T) = parse.(T, split(match(Regex("\"$k\":\\[([^\\]]*)\\]"), l)[1], ","))
"Ju at z, divided by its known zeros; u: last element of U(K)"
function lastval(p, v, z); D = eqs(p, v; detail=true); c = p.c; L = D.U[p.K+1]; for a in D.x; L = kcut(L, nrm(low(ev(c, a), p.K))); end; @assert length(L) == 1; dot(ev(c, z), J(c, L[1]))/(z^2*(1-z)^2*prod((z-a)^2 for a in D.x)); end
function correct(g, u, n; tol=1e-9, smax=.3, steps=8)
    r = safe(g, u); for k in 1:steps
        r === nothing && return u, false; M = try ForwardDiff.jacobian(g, u) catch e; e isa ERRS ? nothing : rethrow() end; (M === nothing || !all(isfinite, M)) && return u, false; w = max.(.2, abs.(u)); F = svd(M*Diagonal(w)); s = -w .* (F.V[:, 1:n]*((F.U[:, 1:n]'*r) ./ F.S[1:n])); maximum(abs.(s ./ w)) > smax && return u, false
        u = u+s; r = safe(g, u); r !== nothing && norm(r) < tol && return u, true
    end; u, false
end
function quality(p, g, u, n); M = ForwardDiff.jacobian(g, u); w = max.(.2, abs.(u)); F = svd(M*Diagonal(w); full=true); y = val.(nodesof(p, u)); dn = min(minimum(abs(a-b) for a in p.pc for b in y), mindist(y)); log10(F.S[n]/F.S[1]) + .5*log10(min(dn, .01)) - .5*log10(1+sum(abs2, u)/length(u)), F.V[:, n+1:end], w; end
function main()
    BLAS.set_num_threads(1); q, K, nT, vv, np = num.(["q", "K", "nT", "vv", "np"]); ords = arr("ords", Int); v0 = arr("v", Float64); la0 = arr("last", Float64); pf = String(match(r"\"prof\":\"([^\"]*)\"", l)[1]); MK = [parse.(Float64, split(a)[2:end]) for a in eachline(ARGS[3]) if startswith(a, "$K ")]; out = ARGS[4]; lim = parse(Float64, ARGS[5]); rng = MersenneTwister(parse(Int, ARGS[6]))
    p = FP(Float64, q, K, ords, nT, "data/"*pf, vv, np); F(v) = eqs(p, v); v0, r = lmw(F, v0; rounds=4, it=40, la=1e-6, tol=1e-13); sv = svdvals(ForwardDiff.jacobian(F, v0)); rk = count(sv .> 1e-9*sv[1]); @printf("residual %.0e rank %d of %d, unknowns %d\n", r, rk, length(sv), length(v0)); flush(stdout); n = rk+nT+1; t0 = time(); t = 0; good = 0
    while time()-t0 < lim
        t += 1; m = rand(rng, MK); o = randperm(rng, nT+1); tgt = m[o]; z0 = rand(rng, la0); x0 = v0[p.nf+1:p.nf+nT]; v = v0; la = 0.0; h = .02; ne = 0; it = 0
        G(la) = z -> [F(z); z[p.nf+1:p.nf+nT] .- (x0 .+ la .* (tgt[1:nT] .- x0)); .1lastval(p, z, z0+la*(tgt[nT+1]-z0))]
        while la < 1 && it < 800 && time()-t0 < lim
            l1 = min(1, la+h); u, ok = correct(G(l1), v, n); it += 1
            if ok; v = u; la = l1; h = min(.1, 1.6h); elseif h > 1e-3; h /= 3
            else
                ne += 1; ne > 40 && break; g = G(la); q0, N, w = quality(p, g, v, n); size(N, 2) == 0 && break; moved = false
                for k in 1:8; it += 1; d = N*randn(rng, size(N, 2)); u, ok = correct(g, v .+ (.2*rand(rng)/maximum(abs, d)) .* w .* d, n); ok || continue; q1, N1, w1 = quality(p, g, u, n); if q1 > q0; v, q0, N, w = u, q1, N1, w1; moved = true; end; end
                moved || break; h = .01
            end
        end
        @printf("%d targets %s: reached %.4f, %d steps, %d moves, %.0f s", t, round.(tgt, digits=3), la, it, ne, time()-t0)
        if la == 1
            v, r = lmw(G(1.0), v; rounds=3, it=30, la=1e-8, tol=1e-13); y = nodesof(p, v); DN = min(mindist([0; 1; y]), minimum(abs(a-b) for a in p.pc for b in y)); O = rows(p, eqs(p, v; detail=true).info)[1]; zm = minimum(abs(o[3])/norm(o[5]) for o in O); g = r < 1e-8 && DN > 1e-5 && zm > 1e-9; good += g; @printf("  r %.0e nodes %.1e z %.0e %s y %s", r, DN, zm, g ? "GOOD" : "-", round.(y, digits=4))
            g && open(out, "a") do h; println(h, "{\"q\":$q,\"K\":$K,\"ords\":[$(join(ords, ","))],\"nT\":$nT,\"NX\":$NX,\"prof\":\"$pf\",\"vv\":$vv,\"np\":$np,\"v\":$(collect(v)),\"last\":$([tgt[nT+1]])}"); end
        end
        println(); flush(stdout); good >= STOPN && break
    end
end
main()
