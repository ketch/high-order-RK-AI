# julia chkz.jl file.jsonl: for every line the residual of redq.jl (FORM from the environment) in double-double, after Newton steps, singular values, sizes
include(get(ENV, "RED", "redr")*".jl"); include("dd.jl")
for (i, l) in enumerate(readlines(ARGS[1]))
    num(k) = parse(Int, match(Regex("\"$k\":(-?\\d+)"), l)[1]); arr(k, T) = parse.(T, split(match(Regex("\"$k\":\\[([^\\]]*)\\]"), l)[1], ",")); wd = String(match(r"\"w\":\"([A-Za-z]*)\"", l)[1]); mk = arr("mk", Float64); v = arr("v", Float64); P = RK(Float64, num("op"), wd, num("K"), mk); Q = RK(DD, num("op"), wd, num("K"), DD.(mk)); n = groups(P)[end]; ni = groups(P; ind=true)[end]
    g = ddres(z -> eqs(Q, z)); r0 = norm(g(v)); z, r = lmd(QF(P, n), g, v; it=50, tol=1e-15, la=1e-10); sv = svdvals(jaco(QF(P, n), z)*Diagonal(max.(.2, abs.(z)))); D = eqs(Q, DD.(z); detail=true); println("$i $wd FORM $FORM RR $RR residual $r0 -> $r moved $(maximum(abs, z .- v)) sv ", join([@sprintf("%.0e", s) for s in sv[[1; ni-1:min(end, ni+1)]]], " "), " sizes ", join([@sprintf("%.0e", Float64(s)) for s in D.sizes], " "))
end
