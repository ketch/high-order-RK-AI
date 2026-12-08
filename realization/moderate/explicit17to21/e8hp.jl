# julia e8hp.jl in.jsonl line out.json marks.json [w1 w2]: high precision for a solution of e8.jl, and the functionals of the stages 12'..17'.
# w1, w2: free nodes of the two stages of order 7 (hidden parameters).
include("e8.jl")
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
function hp()
    setprecision(460); B = BigFloat; l = readlines(ARGS[1])[parse(Int, ARGS[2])]; arr(k) = parse.(Float64, split(match(Regex("\"$k\":\\[([^\\]]*)\\]"), l)[1], ",")); K = parse(Int, match(r"\"K\":(\d+)", l)[1]); mf = arr("mk"); v0 = arr("v")
    s = match(r"\"marks\":\s*\[([^\]]*)\]", read(ARGS[4], String))[1]; mk = [parse(B, strip(x, [' ', '"'])) for x in split(s, ",")]; mk = mk[1:length(mf)]; @assert maximum(abs, mk-mf) < 1e-5; mf = Float64.(mk)
    v0, r0 = lm(v -> eqs(v, mf), v0; tol=1e-16); M = ForwardDiff.jacobian(v -> eqs(v, mf), v0); w = max.(.1, abs.(v0)); pin = pinv(M*Diagonal(w)); v = B.(v0); ok = false; @printf("double residual %.1e\n", r0)
    for it in 1:100; r = eqs(v, mk); m = maximum(abs, r); it % 5 == 1 && @printf("it %d %.1e\n", it, Float64(m)); m < B(10)^-125 && (ok = true; break); v = v .- m .* B.(w .* (pin*Float64.(r ./ m))); end
    @assert ok; E = eqs(v, mk; detail=true); D = E.D;
    h = nul(E.M, 4)[:, 1]; b4 = reduce((a, b) -> padd(a, b, one(B)), [h[j] .* E.C[j] for j in 1:5]); p8(b) = B[i <= length(b) ? b[i] : 0 for i in 2:9]; @assert maximum(abs(b[1]) for b in (E.b..., b4)) == 0
    P = reduce(hcat, p8.((E.b..., b4))); N = nul(Matrix(P'), 4); @assert size(N, 2) == 4                      # columns: functionals on s^1..s^8 that kill b1..b4
    ee = -12*(D+1); z = zero(B); ve = B[0, 1, 0, ee/6, -ee/6, ee/20]; om = Jp(ve); Jo = Jp(om); so = mulx(om, z); ap(f, b) = dot(f, p8(b)); pick(t) = (Q = [ap(N[:, j], b) for b in (om, so, Jo), j in 1:4]; c = Q'*((Q*Q') \ B[t...]); N*c)
    q = sqrt(E.sg^2/4-E.pp); a1, a2 = E.sg/2-q, E.sg/2+q; w1, w2 = length(ARGS) > 5 ? parse.(B, ARGS[5:6]) : (B("0.4"), B("0.8")); y = mulx(mulx(ve, w1), w2)
    Q = [ap(N[:, j], b) for b in (om, so, Jo), j in 1:4]; n14 = N*nul(Q, 3)[:, 1]; p0 = ap(n14, mulx(y, z))/ap(n14, y); st = Any[]
    B7 = [om, Jo, so, ve, mulx(ve, z), mulx(mulx(ve, z), z), B[0, 0, 0, 0, 0, 0, 0, 1]]; M7 = B[i <= length(b) ? b[i] : 0 for b in B7, i in 2:8]; for x in (w1, w2); push!(st, (7, x, M7 \ B[0, 0, 0, 1, x, x^2, 0])); end
    push!(st, (8, p0, n14), (8, a1, pick((1, a1, 0))), (8, a2, pick((1, a2, 0))), (8, E.X, pick((0, 0, 1)))); str(t) = "\""*string(t)*"\""; mm = [E.a; E.a .* mk]
    open(ARGS[3], "w") do g
        println(g, "{\"opening\":\"I alpha\",\"e\":8,\"K\":$K,\"I\":$(length(E.x)),\"source\":\"$(basename(ARGS[1]))\",\"line\":$(ARGS[2]),\"D\":$(str(D)),\"d\":$(str(E.d)),\"marks\":[$(join(str.(mm), ","))],\"x\":[$(join(str.(E.x), ","))],")
        println(g, "\"stages\":[", join(["[$(t[1]),$(str(t[2])),[\"0\",$(join(str.(t[3] ./ maximum(abs, t[3])), ","))]]" for t in st], ",\n"), "]}")
    end
    println("D ", Float64(D), " d ", Float64(E.d), " marks ", Float64.(mm), " chain ", Float64.(E.x), "\nnodes of 12'..17' ", Float64.([t[2] for t in st]))
end
hp()
