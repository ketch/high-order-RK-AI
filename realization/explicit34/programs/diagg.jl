# diagg.jl (rk_explicit34): ranks at solutions of group g, started from pool points of group g-1
# julia diagg.jl WORD K marksfile pool.jsonl g ntries
include(get(ENV, "RED", "redoe")*".jl"); include("dd.jl"); include("nf.jl")
wd = ARGS[1]; K = parse(Int, ARGS[2]); mk = [parse.(Float64, split(l)[2:end]) for l in eachline(ARGS[3]) if startswith(l, "$K ")][1]; g = parse(Int, ARGS[5]); rng = MersenneTwister(7)
P = RK(Float64, 5, wd, K, mk); Q = RK(DD, 5, wd, K, DD.(mk)); G = groups(P); GI = groups(P; ind=true); n = length(start(P, rng))
println("groups $G independent $GI unknowns $n")
pts = [parse.(Float64, split(match(r"\"v\":\[([^\]]*)\]", l)[1], ",")) for l in eachline(ARGS[4]) if occursin("\"j\":$(g-1),", l)]
println("pool points of group $(g-1): $(length(pts))")
f = QF(P, G[g]); gg = ddres(z -> eqs(Q, z; nmax=G[g])[1:G[g]]); nfound = 0
for t in 1:parse(Int, ARGS[6])
    v = rand(rng, pts) .+ 1e-3 .* randn(rng, n)
    z, r = try; lmd(f, gg, v; it=400, tol=1e-13); catch x; (v, Inf); end
    r < 1e-11 || (println("try $t: r = $r"); continue)
    M = jaco(f, z)*Diagonal(max.(.2, abs.(z))); s = svdvals(M); M1 = jaco(QF(P, G[g-1]), z)*Diagonal(max.(.2, abs.(z))); s1 = svdvals(M1)
    x = [0; z[3:1+P.p.I]]; d1 = minimum(abs(x[i]-x[j]) for i in 2:length(x) for j in 1:i-1)
    a1 = GI[g]-2; b1 = min(length(s), GI[g]+1); a2 = GI[g-1]-1; b2 = min(length(s1), GI[g-1]+1)
    println("try $t: r = $r; groups 1..$g: sv[$a1:$b1] = ", join([@sprintf("%.1e", a) for a in s[a1:b1]], " "), "; groups 1..$(g-1): sv[$a2:$b2] = ", join([@sprintf("%.1e", a) for a in s1[a2:b2]], " "), "; min chain node distance ", round(d1, sigdigits=2), " x ", round.(z[3:1+P.p.I], digits=3))
end
