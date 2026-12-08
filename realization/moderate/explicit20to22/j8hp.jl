# julia j8hp.jl in.jsonl line out      : high precision for a solution of j8.jl: out.json (second part, for build_n.py) and out.first.json (first part, for first8s.py)
# julia j8hp.jl first p1 .. p8 out     : first part only
include("j8.jl"); include("n9hp.jl")
function newt(F, v0, G, rk)
    B = BigFloat; w = max.(.1, abs.(v0)); S = svd(ForwardDiff.jacobian(F, v0)*Diagonal(w)); println("singular values ", join([@sprintf("%.0e", x) for x in S.S], " ")); Q = B.(S.U[:, 1:rk]); v = B.(v0)
    for it in 1:60; r = G(v); m = maximum(abs, r); @printf("it %d %.1e\n", it, Float64(m)); @assert isfinite(m); m < B(10)^-115 && return v; M = Q'*ForwardDiff.jacobian(G, v)*Diagonal(B.(w)); s = -B.(w) .* (M'*((M*M') \ (Q'*r))); q = maximum(abs, s ./ w); v = v .+ s .* min(1, B(0.05)/q); end; error("Newton")
end
function wfirst(p, file); D = fpart(p, BigFloat; detail=true); str(t) = "\""*string(t)*"\""; open(g -> println(g, "{\"s\":$(str(p[1])),\"q\":[$(join(str.(D.q[1:7]), ","))],\"x\":[$(join(str.(p[3:8]), ","))]}"), file, "w"); println("first part: s, marks ", Float64.(p[[1, 3, 4, 5]]), " nodes H ", nodes1(D)); end
function mj()
    setprecision(460); if ARGS[1] == "first"; p0 = parse.(Float64, ARGS[2:9]); p0, r = lm(p -> fpart(p, Float64), p0; tol=1e-15); println("double residual ", r); p = newt(p -> fpart(p, Float64), p0, p -> fpart(p, BigFloat), 6); wfirst(p, ARGS[10]); return; end
    l = readlines(ARGS[1])[parse(Int, ARGS[2])]; o = parse(Int, match(r"\"op\":(\d+)", l)[1]); v0 = parse.(Float64, split(match(r"\"v\":\[([^\]]*)\]", l)[1], ",")); OF = opdata(Float64, o); O = opdata(BigFloat, o); v0, r = lm(v -> joint(v, OF, Float64), v0; tol=1e-16); println("double residual ", r)
    v = newt(v -> joint(v, OF, Float64), v0, v -> joint(v, O, BigFloat), 14); p = v[1:8]; wfirst(p, ARGS[3]*".first.json"); writen(eqn([v[9:11]; v[11] .* p[3:5]; v[12:16]], 9, BigFloat[], O; detail=true), O, o, 8, basename(ARGS[1]), ARGS[2], ARGS[3]*".json")
end
mj()
