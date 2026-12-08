# EQ=... julia iawhp.jl in.jsonl line out.json [marks.json]: high precision for a solution of iaw.jl. Chord iteration on independent rows; ALL equations are checked at the end.
include("iaw.jl")
function hp()
    setprecision(430); l = readlines(ARGS[1])[parse(Int, ARGS[2])]; num(k) = parse(Int, match(Regex("\"$k\":(-?\\d+)"), l)[1]); arr(k, T) = (s = match(Regex("\"$k\":\\[([^\\]]*)\\]"), l)[1]; isempty(strip(s)) ? T[] : parse.(T, split(s, ",")))
    e, K, I = num.(["e", "K", "I"]); @assert num("eq") == EQ; ords = arr("ords", Int); v0 = arr("v", Float64); B = BigFloat; mk = B.(arr("mk", Float64))
    if length(ARGS) > 3 && ARGS[4] != "-"; s = match(r"\"marks\":\s*\[([^\]]*)\]", read(ARGS[4], String))[1]; m2 = [parse(B, strip(x, [' ', '"'])) for x in split(s, ",")][1:length(mk)]; @assert maximum(abs, m2-mk) < 1e-5; mk = m2; end
    pf = IA(Float64, e, K, ords, Float64.(mk)); pb = IA(B, e, K, ords, mk); v0, r0 = lm(z -> residw(pf, z), v0; it=80, tol=1e-15); w = max.(.2, abs.(v0)); M = ForwardDiff.jacobian(z -> residw(pf, z), v0)
    F = qr((M*Diagonal(w))', ColumnNorm()); d = abs.(diag(F.R)); k = argmax([d[i] > 1e-12*d[1] ? d[i]/max(i < length(d) ? d[i+1] : 1e-16*d[1], 1e-18) : 0.0 for i in eachindex(d)]); rows = F.p[1:k]; @printf("unknowns %d equations %d rank %d, residual %.1e, gap %.1e %.1e\n", length(v0), size(M, 1), k, r0, d[k], k < length(d) ? d[k+1] : 0.0)
    v = B.(v0); pin = pinv(M[rows, :]*Diagonal(w)); done = false
    for it in 1:90
        it in (4, 8) && (pin = pinv(ForwardDiff.jacobian(z -> residw(pf, z), Float64.(v))[rows, :]*Diagonal(w)))
        r = residw(pb, v); m = maximum(abs, r[rows]); it % 4 == 1 && (@printf("it %d residual %.1e (all %.1e)\n", it, Float64(m), Float64(maximum(abs, r))); flush(stdout)); m < B(10)^-118 && (done = true; break); v = v .- m .* B.(w .* (pin*Float64.(r[rows] ./ m)))
    end
    @assert done; E = residw(pb, v; detail=true); @printf("all equations %.1e\n", Float64(maximum(abs, E.r))); @assert maximum(abs, E.r) < B(10)^-105; mom(nu, k) = dot(nu, pb.mon[:, k+1]); str(z) = "\""*string(z)*"\""
    open(ARGS[3], "w") do h
        println(h, "{\"opening\":\"I alpha\",\"e\":$e,\"K\":$K,\"I\":$I,\"source\":\"$(basename(ARGS[1]))\",\"line\":$(ARGS[2]),\"D\":$(str(E.D)),\"d\":$(str(E.d)),\"marks\":[$(join(str.(E.m), ","))],\"x\":[$(join(str.(E.x), ","))],")
        println(h, "\"stages\":[", join(["[$(f[1]),$(str(f[2])),[$(join([str(mom(f[3], k)) for k in 0:f[1]], ","))]]" for f in E.info], ",\n"), "]}")
    end
    println("w ", E.w, " nodes ", Float64.([a[2] for a in E.info]))
end
hp()
