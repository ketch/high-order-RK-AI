# julia sphp.jl in.jsonl line out.json FIRST.json [which last mark]: high precision (430 bits) for a solution of sp.jl; the marks are taken from FIRST.json; chord iteration, all equations checked
include("sp7.jl")
setprecision(430); const B = BigFloat; l = readlines(ARGS[1])[parse(Int, ARGS[2])]; num(k) = parse(Int, match(Regex("\"$k\":(-?\\d+)"), l)[1]); arr(k, T) = (s = match(Regex("\"$k\":\\[([^\\]]*)\\]"), l)[1]; isempty(strip(s)) ? T[] : parse.(T, split(s, ",")))
q, e, K, I, nW = num.(["q", "e", "K", "I", "nW"]); ords = arr("ords", Int); v0 = arr("v", Float64); mk = arr("mk", Float64); n = length(mk); wh = length(ARGS) > 4 ? parse(Int, ARGS[5]) : 0
s = match(r"\"marks\":\[([^\]]*)\]", read(ARGS[4], String))[1]; m2 = [parse(B, strip(x, [' ', '"', '\n'])) for x in split(s, ",")]; m2 = [m2[1:n-1]; m2[n+wh]]; @assert maximum(abs, m2-mk) < 1e-6
p = SP(Float64, q, e, K, ords, nW, Float64.(m2)); P = SP(B, q, e, K, ords, nW, m2); v0, r0 = lm(z -> eqs(p, z), v0; it=60, tol=1e-15); w = max.(.2, abs.(v0)); println("double precision residual ", r0)
function chord(v)
    pin = nothing
    for it in 1:90
        (it-1) % 5 == 0 && it < 20 && (M = ForwardDiff.jacobian(z -> eqs(p, z), Float64.(v))*Diagonal(w); s = svdvals(M); k = argmax([s[i] > 1e-11*s[1] ? s[i]/max(i < length(s) ? s[i+1] : 0.0, 1e-16) : 0.0 for i in eachindex(s)]); pin = pinv(M; rtol=.5*s[k]/s[1]); it == 1 && @printf("unknowns %d equations %d rank %d, singular values %.1e .. %.1e, next %.1e\n", length(v), size(M, 1), k, s[1], s[k], k < length(s) ? s[k+1] : 0.0))
        r = eqs(P, v); m = maximum(abs, r); v = v .- m .* B.(w .* (pin*Float64.(r ./ m))); it % 4 == 1 && (@printf("it %d residual %.1e\n", it, Float64(m)); flush(stdout)); m < B(10)^-121 && return v
    end
    error("no convergence")
end
v = chord(B.(v0)); D = eqs(P, v; detail=true); c = P.c
mom(nu, k) = (x = zeros(B, c.N+1); x[1] = sqrt(B(12//10)); for _ in 1:k; x = c.TM*x; end; dot(nu, x)); str(z) = "\""*string(z)*"\""
open(ARGS[3], "w") do h
    q == 0 && print(h, "{\"opening\":\"I alpha\",\"D\":$(str(v[3+I])),"); q > 0 && print(h, "{"); println(h, "\"q\":$q,\"e\":$e,\"K\":$K,\"I\":$I,\"source\":\"$(basename(ARGS[1]))\",\"line\":$(ARGS[2]),\"d\":$(str(D.d)),\"marks\":[$(join(str.(D.m), ","))],\"x\":[$(join(str.(D.x), ","))],")
    println(h, "\"stages\":[", join(["[$(f[1]),$(str(f[2])),[$(join([str(mom(f[3], k)) for k in 0:f[1]], ","))]]" for f in D.info], ",\n"), "]}")
end
println("w ", D.w, " nodes ", Float64.([a[2] for a in D.info]))
