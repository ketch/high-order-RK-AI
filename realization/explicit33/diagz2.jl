# diagz2.jl FILE.jsonl: for every point, the stages with relative row scaling |z|/|row| < 1e-6 (index, order, node, value)
include("fp6.jl")
for (li, l) in enumerate(readlines(ARGS[1]))
    num(k) = parse(Int, match(Regex("\"$k\":(-?\\d+)"), l)[1]); arr(k, T) = parse.(T, split(match(Regex("\"$k\":\\[([^\\]]*)\\]"), l)[1], ","))
    q, K, nT, vv, np = num.(["q", "K", "nT", "vv", "np"]); ords = arr("ords", Int); v = arr("v", Float64); pf = String(match(r"\"prof\":\"([^\"]*)\"", l)[1])
    p = FP(Float64, q, K, ords, nT, "data/"*pf, vv, np); D = eqs(p, v; detail=true); O = rows(p, D.info)[1]
    s = join([@sprintf("%d(o%d,y=%.3f):%.0e", i, o[1], o[2], abs(o[3])/norm(o[5])) for (i, o) in enumerate(O) if abs(o[3])/norm(o[5]) < 1e-6], " ")
    @printf("%2d res %.0e x %s small z: %s\n", li, norm(eqs(p, v; quad=false)), round.(D.x, digits=3), s)
end
