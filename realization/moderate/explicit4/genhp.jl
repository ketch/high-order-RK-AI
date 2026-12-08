# julia genhp.jl in.jsonl line out.json [marks.json]: high precision (430 bits) for a solution of gen.jl; chord iteration with the double-precision Jacobian on independent rows; ALL equations are checked at the end
include("gen.jl")
setprecision(430); l = readlines(ARGS[1])[parse(Int, ARGS[2])]; num(k) = parse(Int, match(Regex("\"$k\":(-?\\d+)"), l)[1]); arr(k, T) = (s = match(Regex("\"$k\":\\[([^\\]]*)\\]"), l)[1]; isempty(strip(s)) ? T[] : parse.(T, split(s, ",")))
q, e, K, I, nt = num.(["q", "e", "K", "I", "nt"]); ords = arr("ords", Int); v0 = arr("v", Float64); B = BigFloat; mk = B.(occursin("\"mk\":Float64[]", l) ? Float64[] : arr("mk", Float64))
if length(ARGS) > 3; s = match(r"\"marks\":\[([^\]]*)\]", read(ARGS[4], String))[1]; m2 = [parse(B, strip(x, [' ', '"'])) for x in split(s, ",")][1:length(mk)]; @assert maximum(abs, m2-mk) < 1e-7; mk = m2; end
pf = setup(Float64, q, e, K, ords, nt, Float64.(mk)); pb = setup(B, q, e, K, ords, nt, mk); println("basis check ", maximum(norm(Float64.(a)-b) for (x, y) in zip(pb.U0, pf.U0) for (a, b) in zip(x, y)))
v0, r0 = lm(z -> resid(pf, z), v0; it=50, tol=1e-15); M = ForwardDiff.jacobian(z -> resid(pf, z), v0); w = max.(.2, abs.(v0)); F = qr((M*Diagonal(w))', ColumnNorm()); d = abs.(diag(F.R)); k = argmax([d[i] > 1e-12*d[1] ? d[i]/max(i < length(d) ? d[i+1] : 0.0, 1e-18) : 0.0 for i in eachindex(d)]); rows = F.p[1:k]; @printf("unknowns %d equations %d rank %d gap %.1e %.1e\n", length(v0), size(M, 1), k, d[k], k < length(d) ? d[k+1] : 0.0)
function chord(v)
    pin = nothing
    for it in 1:60
        (it-1) % 6 == 0 && it < 20 && (pin = pinv(ForwardDiff.jacobian(z -> resid(pf, z), Float64.(v))[rows, :]*Diagonal(w)))
        r = resid(pb, v); m = maximum(abs, r[rows]); s = Diagonal(w)*(pin*Float64.(r[rows] ./ m)); v = v .- m .* B.(s); it % 3 == 1 && @printf("it %d residual %.1e (all %.1e)\n", it, Float64(m), Float64(maximum(abs, r))); flush(stdout)
        m < B(10)^-122 && return v
    end
    error("no convergence")
end
v = chord(B.(v0)); D = resid(pb, v; detail=true); @assert maximum(abs, D.r) < B(10)^-110; c = pb.c
mom(nu, k) = (x = zeros(B, c.N+1); x[1] = sqrt(B(12//10)); for _ in 1:k; x = c.TM*x; end; dot(nu, x)); str(z) = "\""*string(z)*"\""
open(ARGS[3], "w") do h
    println(h, "{\"q\":$q,\"e\":$e,\"K\":$K,\"I\":$I,\"source\":\"$(basename(ARGS[1]))\",\"line\":$(ARGS[2]),\"d\":$(str(D.d)),\"marks\":[$(join(str.(D.m), ","))],\"x\":[$(join(str.(D.x), ","))],")
    println(h, "\"stages\":[", join(["[$(f[1]),$(str(f[2])),[$(join([str(mom(f[3], k)) for k in 0:f[1]], ","))]]" for f in D.info], ",\n"), "]}")
end
println("w ", D.w, " nodes ", Float64.([a[2] for a in D.info]))
