# diagz.jl FILE.jsonl LINE: rows of all stages of a first-part point (fp6.jl): order, node, z (scaling of the row), relative z, row norm
include("fp6.jl")
l = readlines(ARGS[1])[parse(Int, ARGS[2])]; num(k) = parse(Int, match(Regex("\"$k\":(-?\\d+)"), l)[1]); arr(k, T) = parse.(T, split(match(Regex("\"$k\":\\[([^\\]]*)\\]"), l)[1], ","))
q, K, nT, vv, np = num.(["q", "K", "nT", "vv", "np"]); ords = arr("ords", Int); v = arr("v", Float64); pf = String(match(r"\"prof\":\"([^\"]*)\"", l)[1])
p = FP(Float64, q, K, ords, nT, "data/"*pf, vv, np); D = eqs(p, v; detail=true); O = rows(p, D.info)[1]
println("residual ", norm(eqs(p, v; quad=false)), " marks ", round.(D.x, digits=5))
for (i, o) in enumerate(O); @printf("stage %2d order %d node %8.4f z %9.2e |z|/|row| %8.1e |row| %8.1e\n", i, o[1], o[2], o[3], abs(o[3])/norm(o[5]), norm(o[5])); end
