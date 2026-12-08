# conv35g.jl LIN OUT: refines the zeros of lin35g.jl (300 bits), converts them to v[1:13] of z35.jl and tests them there; lines: de v[1:13]
include("red35g.jl"); setprecision(BigFloat, 300)
"least-norm steps; the eight equations of eqB without the redundant one"
function newt(f, x; it=40, tol=big(10.)^(-60)); for k in 1:it; r = f(x); all(isfinite, r) || return nothing; w = max.(big(.1), abs.(x)); M = ForwardDiff.jacobian(f, x).*w'; q = [vn(M[i,:]) for i in eachindex(r)]; M = M./q; d = M'*(lu(M*M')\(r./q)); m = norm(d); m > 3 && return nothing; x -= w.*d; m < tol && return x; end; nothing; end
eqC(q, de, sg) = eqB(q, de, sg)[[1,2,3,4,5,6,7,9]]
function tovg(q::Vector{T}, de, sg) where T
    L = left2(q[1:6], de); e = E5g(L, q[7], q[8], q[9], de, sg); X, y7, y8 = e[3:5]; d, c, D = q[7:9]; nod, P = L[1], L[2]; w = [nod*d; y7; y8]; M = moms(c, D); r2 = M[2]-X*M[3]; nu(i) = T[w[i]^k-sum(P[l,i]*w[l]^k for l in 1:4) for k in 1:8]
    N = permutedims(reduce(hcat, [x/vn(x) for x in (nu(5), nu(6), M[1], r2)])); W = T[w[l]^k for l in 1:4, k in 1:8]; S = gsolve(vcat(N, W), vcat(zeros(T, 4, 4), Matrix{T}(I, 4, 4))); Pn = T[sum(S[k,p]*w[j]^k for k in 1:8) for p in 1:4, j in 5:8]
    T[q[1]*d; q[1:3]; q[4]*d; w[5:8]; Pn[1,4]; c; D; X], Pn
end
if abspath(PROGRAM_FILE) == @__FILE__
    out = ARGS[2]; isfile(out) && error("exists"); io = open(out, "w")
    for (i, l) in enumerate(readlines(ARGS[1])); x = split(l); de, sg = parse.(Int, x[1:2]); q = try newt(q->eqC(q, de, sg), parse.(BigFloat, x[3:11])) catch e; e isa ERRS || rethrow(); nothing end; q === nothing && (println(i, " does not converge"); continue); v, Pn = tovg(q, de, sg); e = try eq35(v, de) catch e; e isa ERRS || rethrow(); nothing end; e === nothing && (println(i, " eq35 fails"); continue)
        f = try info35(v, de) catch e; e isa ERRS || rethrow(); nothing end; println(i, " dead ", de, " P(dead) ", round(Float64(maximum(abs.(Pn[de,:]))), sigdigits=1), " eq35 ", round(Float64(maximum(abs.(e))), sigdigits=2), " v ", round.(Float64.(v), digits=4), " ", f === nothing ? "a, a' not real or bounds" : map(x->x isa Number ? round(x, sigdigits=2) : x, f)); flush(stdout); (f === nothing || f.gap < 1e-4 || f.mo > 1e-40) || (println(io, de, " ", join(string.(v), " ")); flush(io)); end
end
