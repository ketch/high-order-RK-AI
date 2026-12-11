# fp6hpz.jl: fp6hp.jl that also prints the scaling z of every row at the refined point (high precision)
# (rk_explicit32: also for first parts without equations; SCALE=1 (default): every equation divided by the norm of its Jacobian row at the start)
const SCALE = get(ENV, "SCALE", "1") == "1"
# From ../explicit4/fphp.jl, for fp6.jl.
# julia fp6hp.jl in.jsonl line out.json [which last mark]: high precision (430 bits) for a solution of fp.jl; chord iteration with the double-precision Jacobian; all equations checked at the end
include("fp6.jl")
setprecision(parse(Int, get(ENV, "BITS", "520"))); const B = BigFloat; l = readlines(ARGS[1])[parse(Int, ARGS[2])]; num(k) = parse(Int, match(Regex("\"$k\":(-?\\d+)"), l)[1]); arr(k, T) = parse.(T, split(match(Regex("\"$k\":\\[([^\\]]*)\\]"), l)[1], ","))
q, K, nT, vv, np = num.(["q", "K", "nT", "vv", "np"]); ords = arr("ords", Int); v0 = arr("v", Float64); last_ = arr("last", Float64); pf_ = String(match(r"\"prof\":\"([^\"]*)\"", l)[1]); prof = pf_ == "-" ? "-" : "data/"*pf_
p = FP(Float64, q, K, ords, nT, prof, vv, np); P = FP(B, q, K, ords, nT, prof, vv, np); NOEQ = isempty(eqs(p, v0)); const SC = NOEQ ? Float64[] : (SCALE ? [max(norm(x), 1e-300) for x in eachrow(ForwardDiff.jacobian(z -> eqs(p, z), v0))] : ones(length(eqs(p, v0)))); es(q, v) = eqs(q, v) ./ SC; NOEQ ? (r0 = 0.0) : ((v0, r0) = lm(v -> es(p, v), v0; it=50, tol=1e-15)); w = max.(.2, abs.(v0))
function chord(v)
    NOEQ && return v
    pin = nothing
    for it in 1:parse(Int, get(ENV, "NIT", "80"))
        (it-1) % 5 == 0 && it < parse(Int, get(ENV, "NJ", "20")) && (M = ForwardDiff.jacobian(z -> es(p, z), Float64.(v))*Diagonal(w); s = svdvals(M); k = argmax([s[i] > 1e-11*s[1] ? s[i]/max(i < length(s) ? s[i+1] : 0.0, 1e-16) : 0.0 for i in eachindex(s)]); haskey(ENV, "HPTOL") && (k = count(s .> parse(Float64, ENV["HPTOL"])*s[1])); pin = haskey(ENV, "LMD") ? (M'*M + (parse(Float64, ENV["LMD"])*s[1])^2*LinearAlgebra.I) \ collect(M') : pinv(M; rtol=.5*s[k]/s[1]); it == 1 && @printf("unknowns %d equations %d rank %d, singular values %.1e .. %.1e, next %.1e\n", length(v), size(M, 1), k, s[1], s[k], k < length(s) ? s[k+1] : 0.0))
        r = es(P, v); m = maximum(abs, r); v = v .- m .* B.(w .* (pin*Float64.(r ./ m))); it % 4 == 1 && (@printf("it %d residual %.1e\n", it, Float64(m)); flush(stdout)); m < B(10)^-121 && return v
    end
    error("no convergence")
end
v = chord(B.(v0)); D = eqs(P, v; detail=true); O = rows(P, D.info)[1]; for (i, o) in enumerate(O); @printf("stage %2d order %d node %.4f z %.3e relative %.3e\n", i, o[1], Float64(o[2]), Float64(o[3]), Float64(abs(o[3])/norm(o[5]))); end; flush(stdout); c = P.c; L = D.U[K+1]; for z in D.x; global L = cut(L, nrm(low(ev(c, z), K))); end; @assert length(L) == 1; Ju = J(c, L[1]); g(z) = dot(ev(c, z), Ju)
X = map(last_) do z; z = B(z); for _ in 1:12; h = B(10)^-40; z -= g(z)*2h/(g(z+h)-g(z-h)); end; @assert abs(g(z)) < B(10)^-100; z; end
mom(nu, k) = (e = zeros(B, c.N+1); e[1] = sqrt(B(12//10)); for _ in 1:k; e = c.TM*e; end; dot(nu, e)); str(z) = "\""*string(z)*"\""
open(ARGS[3], "w") do h
    println(h, "{\"K\":$K,\"q\":$q,\"w\":$(nT+NX+1),\"source\":\"$(basename(ARGS[1]))\",\"line\":$(ARGS[2]),\"prof\":\"$pf_\",\"marks\":[$(join(str.([D.x; X]), ","))],"); println(h, "\"stages\":[", join(["[$(f[1]),$(str(f[2])),[$(join([str(mom(f[3], k)) for k in 0:f[1]], ","))]]" for f in D.info], ",\n"), "]}")
end
println("marks ", Float64.([D.x; X]), " nodes ", Float64.([f[2] for f in D.info]))
