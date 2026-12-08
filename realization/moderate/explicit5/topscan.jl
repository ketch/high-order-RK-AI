# julia topscan.jl q e K marksfile w seconds seed: zeros of the necessary conditions topk (sp7.jl) on (d, a, chain nodes)
include("sp7.jl")
"the same conditions with all coefficients of the elements as unknowns (also for 2(k+1) >= e+1)"
function topall(p::SP{T}, hz, w, lv) where T
    S = eltype(hz); c = p.c; e, I = p.e, p.I; d = hz[1]; .2 < val(d) < 2.5 || throw(DomainError(val(d), "d")); m = [hz[2]; hz[2] .* p.mk]; x = hz[3:2+I]; i = 2+I; wt(y) = (1-d*y)*prod(1-d*y-a for a in m)
    psi = [nrm(low(integral(c, 1/d, y -> wt(y)*prod(y-x[u] for u in k+1:I; init=one(d))), e+1)) for k in 0:I]; R = [basis(zero(T), c.N, T)]; p.q >= e && push!(R, basis(one(T), c.N, T)); for a in 0:p.q-1-e; push!(R, integral(c, one(T), y -> y^a)); end
    us = Vector{S}[]; r = S[]
    for k in lv
        u = S[a <= e+1 ? hz[i+a] : zero(S) for a in 1:c.N+1]; i += e+1; for q in us; u = u .- dot(q, u) .* q; end; u = nrm(u); push!(us, u)
        for g in R; push!(r, dot(nrm(low(g, e)), u)); end; for a in 0:k; push!(r, dot(nrm(low(psi[a+1], e)), u)); push!(r, dot(nrm(low(vec(psi[a+2]'*c.JM), e)), u)); end
    end
    r
end
function main()
    q, e, K = parse.(Int, ARGS[1:3]); MK = [parse.(Float64, split(l)[2:end]) for l in eachline(ARGS[4]) if startswith(l, "$K ")]; w = parse(Int, ARGS[5]); lim = parse(Float64, ARGS[6]); rng = MersenneTwister(parse(Int, ARGS[7])); BLAS.set_num_threads(1)
    p = SP(Float64, q, e, K, Int[], 4, MK[1]); sr = 1+(q >= e)+max(0, q-e); lv = [w-1-j for j in 0:w-1 if 2(w-j)+sr > e-j]; nz = length(lv)*(e+1); println("conditions on d, a, x: ", sum(2(k+1)+sr-e+(w-1-k) for k in lv), "; levels k ", lv, " unknowns ", 2+p.I+nz); t0 = time(); n = 0; best = Float64[]
    while time()-t0 < lim
        n += 1; P = withmk(p, rand(rng, MK)); hz = vcat(.45+.6rand(rng), .3+.65rand(rng), -.1 .+ 1.5rand(rng, p.I), randn(rng, nz)); f(z) = topall(P, z, w, lv); hz, r = lm(f, hz; it=300, pat=25); push!(best, r); r < 1e-9 || continue
        x = hz[3:2+p.I]; sv = svdvals(ForwardDiff.jacobian(f, hz)); @printf("%d r %.0e d %.4f a %.4f x %s mind %.0e rank %d of %d, sv %.0e %.0e\n", n, r, hz[1], hz[2], round.(x, digits=4), mindist([x; 0; 1]), count(sv .> 1e-9*sv[1]), length(hz), sv[1], sv[count(sv .> 1e-9*sv[1])]); flush(stdout)
    end
    println(n, " starts, best ", srt(best, 10))
end
main()
