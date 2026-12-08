# julia n9hp.jl in.jsonl line out.json marks.json|- : high precision for a solution of n9.jl, and the functionals of the stages 16'..20' (marks.json for K = 8, 10; - for K = 9)
include("n9.jl")
"functionals of the stages 16'..20' and the json file for build_n.py"
function writen(E, O, o, K, src, line, file)
    B = BigFloat; res = maximum(abs, E.Fm'*hcat(E.e...)); @printf("F on the basis of U(9): %.1e\n", Float64(res)); @assert res < 1e-90; z = zero(B); d = E.d; pd(b, n) = B[i <= length(b) ? b[i] : 0 for i in 2:n+1]; ap(f, b) = dot(f, pd(b, length(f))); N9 = E.Fm[2:10, :]; u, b, ju = E.u, E.b, E.ju; qq(f) = mulx(f, z)
    pick(N, bs, t) = (Q = [ap(N[:, j], b) for b in bs, j in 1:size(N, 2)]; N*(Q'*((Q*Q') \ B.(collect(t))))); L0 = d*O.L0; jb1 = E.jb-E.b1*pv(ju)[1:length(E.jb)]; c = E.c; y1 = E.y1
    # 16' (order 8): 1, y1 on u, q u; 0 on J u, J b; b1c, y1 b1c on b, q b (modulo 13', 14', 15').  17' (order 9): kills J u, J b1, c; not 0 on (q-y1) u.
    lsq(fs, vals, n) = (M = B[pd(f, n)[j] for f in fs, j in 1:n]; s = [maximum(abs, M[i, :]) for i in 1:length(fs)]; M = M ./ s; M'*((M*M') \ (B.(collect(vals)) ./ s)))
    st = [(8, y1, lsq((u, qq(u), ju, b, E.jb), (1, y1, 0, E.b1, 0), 8)), (9, E.y2, pick(N9, (c, jb1, ju, mulx(u, y1)), (0, 0, 0, 1))), (9, y1, pick(N9, (c, jb1, ju), (0, 0, 1))), (9, E.y4, pick(N9, (c, jb1), (0, 1))), (9, E.X, pick(N9, (c,), (1,)))]
    str(t) = "\""*string(t)*"\""; mm = [E.a; E.m]; toS(f) = (g = [f[j]/d^j for j in eachindex(f)]; g ./ maximum(abs, g))
    open(file, "w") do g
        println(g, "{\"opening\":$o,\"fam\":\"$(OP[o][1])\",\"par\":\"$(OP[o][2])\",\"e\":9,\"K\":$K,\"I\":$(length(E.x)),\"source\":\"$src\",\"line\":$line,\"d\":$(str(d)),\"marks\":[$(join(str.(mm), ","))],\"x\":[$(join(str.(E.x ./ d), ","))],")
        println(g, "\"stages\":[", join(["[$(t[1]),$(str(t[2]/d)),[\"0\",$(join(str.(toS(t[3])), ","))]]" for t in st], ",\n"), "]}")
    end
    println("opening $o d ", Float64(d), " marks ", Float64.(mm), " chain*d ", Float64.(E.x), "\nnodes*d of 16'..20' ", Float64.([t[2] for t in st]))
end
function hpn()
    setprecision(460); B = BigFloat; l = readlines(ARGS[1])[parse(Int, ARGS[2])]; arr(k) = (s = match(Regex("\"$k\":\\[([^\\]]*)\\]"), l)[1]; isempty(s) ? Float64[] : parse.(Float64, split(s, ","))); K = parse(Int, match(r"\"K\":(\d+)", l)[1]); o = parse(Int, match(r"\"op\":(\d+)", l)[1]); mf = arr("mk"); v0 = arr("v")
    mk = B[]; if K != 9; s = match(r"\"marks\":\s*\[([^\]]*)\]", read(ARGS[4], String))[1]; mk = [parse(B, strip(x, [' ', '"'])) for x in split(s, ",")][1:length(mf)]; @assert maximum(abs, mk-mf) < 1e-5; mf = Float64.(mk); end
    OF = opdata(Float64, o); O = opdata(B, o); G(v) = eqn(v, K, mf, OF); v0, r0 = lm(G, v0; tol=1e-16); w = max.(.1, abs.(v0)); F = svd(ForwardDiff.jacobian(G, v0)*Diagonal(w)); @printf("double residual %.1e, singular values %s\n", r0, join([@sprintf("%.0e", x) for x in F.S], " ")); Q = B.(F.U[:, 1:8]); v = B.(v0); ok = false
    for it in 1:60; r = eqn(v, K, mk, O); m = maximum(abs, r); @printf("it %d %.1e\n", it, Float64(m)); @assert isfinite(m) "Newton"; m < B(10)^-118 && (ok = true; break); M = Q'*ForwardDiff.jacobian(v -> eqn(v, K, mk, O), v)*Diagonal(B.(w)); s = -B.(w) .* (M'*((M*M') \ (Q'*r))); q = maximum(abs, s ./ w); v = v .+ s .* min(1, B(0.05)/q); end; @assert ok "Newton"; @printf("change of the unknowns %.1e\n", Float64(maximum(abs, v-v0)))
    writen(eqn(v, K, mk, O; detail=true), O, o, K, basename(ARGS[1]), ARGS[2], ARGS[3])
end
if abspath(PROGRAM_FILE) == joinpath(@__DIR__, "n9hp.jl"); hpn(); end
