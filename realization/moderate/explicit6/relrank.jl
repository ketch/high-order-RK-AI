# julia relrank.jl in.jsonl line: which equations of sp5.jl are independent at a solution (rank after each equation, in two orders)
include("sp8.jl")
l = readlines(ARGS[1])[parse(Int, ARGS[2])]; num(k) = parse(Int, match(Regex("\"$k\":(-?\\d+)"), l)[1]); arr(k, T) = parse.(T, split(match(Regex("\"$k\":\\[([^\\]]*)\\]"), l)[1], ","))
function main()
    q, e, K, I, nW = num.(["q", "e", "K", "I", "nW"]); ords = arr("ords", Int); v = arr("v", Float64); mk = arr("mk", Float64); p = SP(Float64, q, e, K, ords, nW, mk); v, r = lm(z -> eqs(p, z), v; it=50); M = ForwardDiff.jacobian(z -> eqs(p, z), v)*Diagonal(max.(.2, abs.(v)))
    sv = svdvals(M); println("residual $r, unknowns $(length(v)), singular values ", join([@sprintf("%.0e", s) for s in sv], " ")); rk = count(sv .> 1e-9*sv[1]); n = size(M, 1); m0 = length(eqs(p, v; detail=true).r); @assert n == m0
    N = [norm(M[i, :]) for i in 1:n]; println("row norms ", join([@sprintf("%.0e", s) for s in N], " "))
    inc(o) = (Q = Vector{Float64}[]; d = Float64[]; for i in o; u = M[i, :]/N[i]; for _ in 1:2, a in Q; u -= dot(a, u)*a; end; push!(d, norm(u)); norm(u) > 1e-7 && push!(Q, u/norm(u)); end; d)
    println("distance to the span of the earlier rows, forward:  ", join(["$i:"*@sprintf("%.0e", a) for (i, a) in zip(1:n, inc(1:n))], " ")); println("backward: ", join(["$i:"*@sprintf("%.0e", a) for (i, a) in zip(n:-1:1, inc(n:-1:1))], " "))
end
main()
