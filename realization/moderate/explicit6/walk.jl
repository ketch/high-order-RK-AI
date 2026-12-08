# Moves inside a solution set of eqs(p, v) = 0 (used by sp10.jl): Newton corrections with a fixed number n of singular values, quality, random walk
admis(D) = (s = [a[2] for a in D.info]; (mindist([0.0; 1.0; D.x; s]), minimum(abs(1-D.d*z-a) for z in [D.x; s] for a in [0; D.m])))
isgood(D) = (a = admis(D); s = [z[2] for z in D.info]; a[1] > 1e-4 && a[2] > 1e-5 && .05 < abs(D.d) < 4 && abs(D.m[1]) > .02 && D.left == 0 && maximum(abs, [D.x; s; D.m]) < 20)
function correct(g, u, n; tol=1e-9, smax=.3, steps=8)
    r = safe(g, u); for k in 1:steps
        r === nothing && return u, false; M = try ForwardDiff.jacobian(g, u) catch e; e isa ERRS ? nothing : rethrow() end; (M === nothing || !all(isfinite, M)) && return u, false; w = max.(.2, abs.(u)); F = svd(M*Diagonal(w)); s = -w .* (F.V[:, 1:n]*((F.U[:, 1:n]'*r) ./ F.S[1:n])); maximum(abs.(s ./ w)) > smax && return u, false
        u = u+s; r = safe(g, u); r !== nothing && norm(r) < tol && return u, true
    end; u, false
end
"larger is better: relative size of the smallest used singular value, distances of the nodes (from each other and from the marks), |d|, |a|, size of the nodes; and a basis of the tangent space"
function quality(p, g, u, n)
    M = ForwardDiff.jacobian(g, u); w = max.(.2, abs.(u)); F = svd(M*Diagonal(w); full=true); D = eqs(p, u; detail=true); a = admis(D); s = [z[2] for z in D.info]; b = maximum(abs, [D.x; s])
    .3log10(F.S[n]/F.S[1]) + log10(min(a[1], .01)+1e-12) + log10(min(a[2], .01)+1e-12) + log10(min(abs(D.m[1]), .1)) - 2log10(max(b, 3)), F.V[:, n+1:end], w
end
function improve(p, g, v, n, rng, tries; st=.05, stop=isgood)
    q0, N, w = quality(p, g, v, n); acc = 0; size(N, 2) == 0 && return v, acc
    for k in 1:tries
        d = N*randn(rng, size(N, 2)); u, ok = correct(g, v .+ (st*(.3+rand(rng))/maximum(abs, d)) .* w .* d, n); better = false
        if ok; q1, N1, w1 = quality(p, g, u, n); if q1 > q0; v, q0, N, w = u, q1, N1, w1; better = true; acc += 1; end; end; st = clamp(better ? 1.5st : .85st, 1e-5, .4); k % 20 == 0 && stop(eqs(p, v; detail=true)) && break
    end
    v, acc
end
