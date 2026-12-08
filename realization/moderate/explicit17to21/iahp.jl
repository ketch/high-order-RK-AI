# julia iahp.jl in.jsonl line out.json [marks.json]: high precision (430 bits) for a solution of ia.jl. Chord iteration; unknowns chosen by pivoted QR; all equations are used (square after the choice).
include("ia.jl")
function hp()
    setprecision(430); l = readlines(ARGS[1])[parse(Int, ARGS[2])]; num(k) = parse(Int, match(Regex("\"$k\":(-?\\d+)"), l)[1]); arr(k, T) = (s = match(Regex("\"$k\":\\[([^\\]]*)\\]"), l)[1]; isempty(strip(s)) ? T[] : parse.(T, split(s, ",")))
    e, K, I = num.(["e", "K", "I"]); ords = arr("ords", Int); v0 = arr("v", Float64); B = BigFloat; mk = B.(arr("mk", Float64))
    if length(ARGS) > 3; s = match(r"\"marks\":\s*\[([^\]]*)\]", read(ARGS[4], String))[1]; m2 = [parse(B, strip(x, [' ', '"'])) for x in split(s, ",")][1:length(mk)]; @assert maximum(abs, m2-mk) < 1e-5 (Float64.(m2), Float64.(mk)); mk = m2; end
    pf = IA(Float64, e, K, ords, Float64.(mk)); pb = IA(B, e, K, ords, mk); v0, r0 = lm(z -> resid(pf, z), v0; it=80, tol=1e-15); w = max.(.2, abs.(v0)); M = ForwardDiff.jacobian(z -> resid(pf, z), v0)*Diagonal(w); sv = svdvals(M); @printf("unknowns %d equations %d, double residual %.1e, singular values %.1e .. %.1e\n", length(v0), size(M, 1), r0, sv[1], sv[end])
    v = B.(v0); pin = pinv(M); done = false
    for it in 1:80
        it in (4, 8) && (pin = pinv(ForwardDiff.jacobian(z -> resid(pf, z), Float64.(v))*Diagonal(w)))
        r = resid(pb, v); m = maximum(abs, r); it % 4 == 1 && (@printf("it %d residual %.1e\n", it, Float64(m)); flush(stdout)); m < B(10)^-118 && (done = true; break); v = v .- m .* B.(w .* (pin*Float64.(r ./ m)))
    end
    @assert done; E = resid(pb, v; detail=true); c = pb.c; mom(nu, k) = dot(nu, pb.mon[:, k+1]); str(z) = "\""*string(z)*"\""
    open(ARGS[3], "w") do h
        println(h, "{\"opening\":\"I alpha\",\"e\":$e,\"K\":$K,\"I\":$I,\"source\":\"$(basename(ARGS[1]))\",\"line\":$(ARGS[2]),\"D\":$(str(E.D)),\"d\":$(str(E.d)),\"marks\":[$(join(str.(E.m), ","))],\"x\":[$(join(str.(E.x), ","))],")
        println(h, "\"stages\":[", join(["[$(f[1]),$(str(f[2])),[$(join([str(mom(f[3], k)) for k in 0:f[1]], ","))]]" for f in E.info], ",\n"), "]}")
    end
    println("w ", E.w, " nodes ", Float64.([a[2] for a in E.info]))
end
hp()
