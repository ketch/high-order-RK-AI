# julia tw3.jl WORD K marks starts: where the Newton paths of redw.jl end: sizes, singular values, direction of the least one, Newton step, change of the Jacobian
include(get(ENV, "RED", "redw")*".jl"); include("dd.jl"); include("nf.jl"); r2(x) = round.(Float64.(x), sigdigits=2); BLAS.set_num_threads(1)
wd = ARGS[1]; K = parse(Int, ARGS[2]); mk = [parse.(Float64, split(l)[2:end]) for l in eachline(ARGS[3]) if startswith(l, "$K ")][1]; P = RK(Float64, 5, wd, K, mk); Q = RK(DD, 5, wd, K, DD.(mk)); n = groups(P)[end]; f = QF(P, n); g = ddres(z -> eqs(Q, z)); rng = MersenneTwister(7); nm = names(P); i = 1+P.p.I; for (a, k) in enumerate(P.hom), b in 1:k; global i += 1; nm[i] = "h$a.$b"; end
"matrices whose loss of rank could stop a path: smallest relative singular values"
function inner(v); L = Any[]; ic, il, it = parts(P); C = chain(P, v[ic]); Z = lower(P, v[il]; L=L); end
for t in 1:parse(Int, ARGS[4])
    v = start(P, rng); z, r, k, why = nflow(f, g, v; nst=400, renorm=x -> hnorm(P, x)); M = jaco(f, z); w = max.(.2, abs.(z)); F = svd(M*Diagonal(w)); q = g(z); s = -(F.V*((F.U'*q) ./ F.S)); D = eqs(Q, DD.(z); detail=true); i = argmax(abs.(M*Diagonal(w))); c = [norm(M[:, j])*w[j] for j in 1:length(z)]; o = sortperm(-c)[1:4]; rw = [norm(M[j, :] .* w) for j in 1:n]
    println("$t $why steps $k r ", r2(r), " |s| ", r2(norm(s)), " S ", r2(F.S[[1, 2, n-1, n]]), " large columns ", [(nm[j], r2(c[j])) for j in o], " rows ", r2(rw), " sizes ", r2(D.sizes), " residual ", r2(q), " d ", r2(z[1]), " a ", r2(z[2]), " x ", r2(z[3:1+P.p.I]), " y ", r2(z[end-P.ny+1:end])); flush(stdout)
end
