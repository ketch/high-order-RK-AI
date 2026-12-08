# RED=redq|redr2 FORM=fit julia dump.jl pool.jsonl WORD op K marks level out.ser: functionals of the points of a pool (groups 1..level solved), for conv.jl
include(ENV["RED"]*".jl"); include("dd.jl"); using Serialization; setprecision(300)
wd = ARGS[2]; op = parse(Int, ARGS[3]); K = parse(Int, ARGS[4]); mk = [parse.(Float64, split(l)[2:end]) for l in eachline(ARGS[5]) if startswith(l, "$K ")][1]; lev = parse(Int, ARGS[6]); Q = RK(BigFloat, op, wd, K, BigFloat.(mk)); P = RK(Float64, op, wd, K, mk); D2 = RK(DD, op, wd, K, DD.(mk)); G = groups(P); out = []
for l in readlines(ARGS[1])
    lev > 0 && !occursin("\"j\":$lev,", l) && continue; v = parse.(Float64, split(match(r"\"v\":\[([^\]]*)\]", l)[1], ",")); n = lev == 0 ? G[end] : G[lev]; v, r = lmd(QF(P, n), ddres(z -> eqs(D2, z)[1:n]), v; it=30, tol=1e-15); D = eqs(Q, BigFloat.(v); detail=true); c = Q.p.c; d = Q.e+1; TM = c.TM[1:d, 1:d]; O = Q.p.O; G6 = hcat(O.G3, O.Q3)[1:d, :]; a = D.L[1]
    M = hcat(G6'*a[3], G6'*a[4], G6'*(TM'*a[4])); u3 = hcat(M, (compl6 = D.S6; G6'*compl6 |> X -> zeros(BigFloat, 6, 0))); R6 = D.S6[:, 3:end]; Mr = hcat(R6'*a[3], R6'*a[4], R6'*(TM'*a[4])); F = qr(BigFloat.(Mr)); q = Matrix(F.Q*Matrix{BigFloat}(LinearAlgebra.I, 4, 4))[:, 4]; c1 = R6*q; println("residual $r, kernel ", Float64(norm(Mr'*q)/norm(Mr)))
    T = Any[]; push!(T, c1); for b in D.L[2:end]; b[1] == :single ? push!(T, b[3]) : b[1] in (:triple, :top) ? push!(T, (b[3], b[4])) : nothing; end; nn = length(v)-P.ny; push!(out, (chain=v[1:1+P.p.I], targets=T, nodes=v[nn+1:end], r=Float64.(D.r)))
end
serialize(ARGS[7], out); println(length(out), " points")
