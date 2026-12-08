# julia e9hp.jl in.jsonl line out.json marks.json|- [random seed]: high precision for a solution of e9.jl, and the functionals of the stages 12'..21' (marks.json for K = 8, 10; - for K = 9: the marks are free and are taken from the solution)
# Hidden parameters: the nodes w1, w2 of 12', 13' and a1, a2 of 15', 16'; chosen at random so that all nodes are well separated. Node of 17': y1 = ph1(q b3)/ph1(b3), b3 = (q-a1)(q-a2) om.
include("e9.jl")
"basis (columns) of the null space of M, whose rank is r; full pivoting"
function nul(M0, r)
    M = copy(M0); m, n = size(M); pr = Int[]; pc = Int[]
    for k in 1:r
        b = (0, 0); q = zero(M[1]); for i in 1:m, j in 1:n; (i in pr || j in pc) && continue; abs(M[i, j]) > q && (q = abs(M[i, j]); b = (i, j)); end
        push!(pr, b[1]); push!(pc, b[2]); M[b[1], :] ./= M[b...]; for i in 1:m; i == b[1] || (M[i, :] .-= M[i, b[2]] .* M[b[1], :]); end
    end
    rest = [abs(M[i, j]) for i in 1:m if !(i in pr) for j in 1:n if !(j in pc)]; isempty(rest) || (@printf("rank %d, remainder %.1e\n", r, Float64(maximum(rest))); @assert maximum(rest) < big(10.0)^-90)
    fr = setdiff(1:n, pc); N = zeros(eltype(M), n, length(fr)); for (c, j) in enumerate(fr); N[j, c] = 1; for k in 1:r; N[pc[k], c] = -M[pr[k], j]; end; end; N
end

function hp9()
    setprecision(460); B = BigFloat; l = readlines(ARGS[1])[parse(Int, ARGS[2])]; arr(k) = parse.(Float64, split(match(Regex("\"$k\":\\[([^\\]]*)\\]"), l)[1], ",")); K = parse(Int, match(r"\"K\":(\d+)", l)[1]); mf = arr("mk"); v0 = arr("v"); y40 = parse(Float64, match(r"\"y4\":([-0-9.e]+)", l)[1]); sgn = parse(Int, match(r"\"sgn\":(-?\d+)", l)[1]); pm = Int.(arr("pm")); rng = MersenneTwister(length(ARGS) > 4 ? parse(Int, ARGS[5]) : 1)
    if ARGS[4] == "-"; mk = parse.(B, string.(mf)); else; s = match(r"\"marks\":\s*\[([^\]]*)\]", read(ARGS[4], String))[1]; mk = [parse(B, strip(x, [' ', '"'])) for x in split(s, ",")][1:length(mf)]; end; @assert maximum(abs, mk-mf) < 1e-5; mf = Float64.(mk)
    v0, r0 = lm(v -> eq9(v, mf, sgn, pm), v0; tol=1e-16); M = ForwardDiff.jacobian(v -> eq9(v, mf, sgn, pm), v0); w = max.(.1, abs.(v0)); F = svd(M*Diagonal(w)); pin = F.V*Diagonal(1 ./ F.S)*F.U'; @printf("double residual %.1e, singular values %s\n", r0, join([@sprintf("%.0e", x) for x in F.S], " ")); v = B.(v0); ok = false
    n0 = big(1.0); for it in 1:60; r = eq9(v, mk, sgn, pm); m = maximum(abs, r); @printf("it %d %.1e\n", it, Float64(m)); @assert isfinite(m) "Newton"; m < B(10)^-120 && (ok = true; break); M = ForwardDiff.jacobian(v -> eq9(v, mk, sgn, pm), v)*Diagonal(B.(w)); s = -B.(w) .* (M'*((M*M') \ r)); q = maximum(abs, s ./ w); v = v .+ s .* min(1, B(0.05)/q); end; @assert ok "Newton"; @printf("change of the unknowns %.1e\n", Float64(maximum(abs, v-v0)))
    E = eq9(v, mk, sgn, pm; detail=true); z = zero(B); om, u, ju = E.om, E.u, E.ju; so = mulx(om, z); su = mulx(u, z); sl = finish(E); H = sl[argmin([abs(Float64(q.y4)-y40) for q in sl])]; b = H.b; y4 = H.y4; qz = quad(H.Q); @assert qz !== nothing; @printf("y4 %.6f (search %.6f)\n", Float64(y4), y40); res = E.Fm'*hcat(E.e...); maximum(abs, res) < 1e-100 || (println("F on e1, e2, e4: ", Float64.(res)); error("kernel")); @assert maximum(abs, b[10:end]) < 1e-100; d = E.d
    pd(b, n) = B[i <= length(b) ? b[i] : 0 for i in 2:n+1]; ap(f, b) = dot(f, pd(b, length(f))); ve = vq(E.D, d); pick(N, bs, t) = (Q = [ap(N[:, j], b) for b in bs, j in 1:size(N, 2)]; N*(Q'*((Q*Q') \ B.(collect(t)))))
    N9 = E.Fm[2:10, :]; Z(f) = maximum(abs, f) < 1e-80; ph1 = N9*nul([ap(N9[:, j], c) for c in (u, su, ju, b), j in 1:5], 4)[:, 1]; known = Float64.([0; d; E.x; E.X; y4; qz]); best = (-1.0,)
    for tr in 1:3000
        a1, a2, w1, w2 = B.(round.(-.1 .+ 1.2rand(rng, 4), digits=4)); b3 = mulx(mulx(om, a1), a2); y1 = ap(ph1, mulx(b3, z))/ap(ph1, b3); q = Float64.([a1, a2, w1, w2, y1]); maximum(abs, q) > 1.8 && continue; m = min(mindist(q), minimum(abs(a-b) for a in q for b in known)); m > best[1] || continue
        N8 = nul(Matrix(reduce(hcat, [pd(c, 8) for c in (u, su, ju, b3, b)])'), 5); n14 = N8*nul([ap(N8[:, j], c) for c in (om, so), j in 1:3], 2)[:, 1]; y = mulx(mulx(ve, w1), w2); p0 = ap(n14, mulx(y, z))/ap(n14, y); abs(p0) > 1.8 && continue
        m = min(m, minimum(abs(Float64(p0)-c) for c in [q; known])); m > best[1] && (best = (m, a1, a2, w1, w2, y1, p0, N8, n14))
    end
    @assert length(best) > 1 "hidden"; m, a1, a2, w1, w2, y1, p0, N8, n14 = best; @printf("separation of the hidden nodes %.4f\n", m); st = Any[]; nb = maximum(abs, b)
    B7 = [om, u, so, ve, mulx(ve, z), mulx(mulx(ve, z), z), B[0, 0, 0, 0, 0, 0, 0, 1]]; M7 = B[i <= length(c) ? c[i] : 0 for c in B7, i in 2:8]; for x in (w1, w2); push!(st, (7, x, M7 \ B[0, 0, 0, 1, x, x^2, 0])); end; n1, n2 = qz
    push!(st, (8, p0, n14), (8, a1, pick(N8, (om, so), (1, a1))), (8, a2, pick(N8, (om, so), (1, a2))), (9, y1, ph1), (9, n1, pick(N9, (u, su, ju, b), (1, n1, 0, 0))), (9, n2, pick(N9, (u, su, ju, b), (1, n2, 0, 0))), (9, y4, pick(N9, (ju, b), (0, 1))), (9, E.X, pick(N9, (ju,), (1,))))
    # conditions of the stages of order 9: each functional kills J f and (q-node) f for f in the current U(8)
    chk(i, fs) = for f in fs; nu, nd = st[i][3], st[i][2]; q = max(abs(ap(nu, Jp(f[1:min(end, 9)]))), abs(ap(nu, mulx(f[1:min(end, 9)], nd))))/maximum(abs, nu); q < 1e-70 || @printf("stage %d': condition violated, %.1e\n", i+11, Float64(q)); end; c5 = mulx(mulx(om, a1), a2)
    chk(6, (u, su, ju, b, c5)); chk(7, (u, su, ju, b)); chk(8, (mulx(u, n1), ju, b)); chk(9, (ju, b)); chk(10, (ju,))
    str(t) = "\""*string(t)*"\""; mm = [E.a; E.a .* mk]; toS(f) = (g = [f[j]/d^j for j in eachindex(f)]; g ./ maximum(abs, g))
    open(ARGS[3], "w") do g
        println(g, "{\"opening\":\"I alpha\",\"e\":9,\"K\":$K,\"I\":$(length(E.x)),\"source\":\"$(basename(ARGS[1]))\",\"line\":$(ARGS[2]),\"D\":$(str(E.D)),\"d\":$(str(d)),\"marks\":[$(join(str.(mm), ","))],\"x\":[$(join(str.(E.x ./ d), ","))],")
        println(g, "\"stages\":[", join(["[$(t[1]),$(str(t[2]/d)),[\"0\",$(join(str.(toS(t[3])), ","))]]" for t in st], ",\n"), "]}")
    end
    println("D ", Float64(E.D), " d ", Float64(d), " marks ", Float64.(mm), " chain*d ", Float64.(E.x), "\nnodes*d of 12'..21' ", Float64.([t[2] for t in st]))
end
hp9()
