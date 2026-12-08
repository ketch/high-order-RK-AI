# conv35.jl LIN OUT: refines the zeros of lin35c.jl (300 bits, least-norm steps on eq8), converts them to the unknowns v[1:13] of z35.jl and tests them there (12 equations, moments, gaps, weights); lines: de v[1:13]
include("red35.jl"); setprecision(BigFloat, 300)
function newt(f, x; it=40, tol=big(10.)^(-60)); for k in 1:it; r = f(x); all(isfinite, r) || return nothing; w = max.(big(.1), abs.(x)); M = ForwardDiff.jacobian(f, x).*w'; q = [vn(M[i,:]) for i in eachindex(r)]; M = M./q; d = M'*(lu(M*M')\(r./q)); m = norm(d); m > 3 && return nothing; x -= w.*d; m < tol && return x; end; nothing; end
"values P (4 x 8) and v[1:13] (stage 17 = the node of the functional that kills J L2)"
function tov(q::Vector{T}, de) where T
    L = left2(q[1:6], de); r, X, s, p, j, m = right5(L, q[7], q[8], q[9], de); d, c, D = q[7:9]; nod, P = L[1], L[2]; i = argmax([vn(j[:,1]), vn(j[:,2])]); u = j[:,i]; k = argmax(abs.(val.(u))); ya = (m*u)[k]/u[k]; yb = s-ya      # image of j = L1 (killed by nu7); m on L1: y8, on L2/L1: y7
    y8, y7 = ya, yb; w = [nod[1:4]*d; nod[5:6]*d; y7; y8]; M = moms(c, D); r2 = M[2]-X*M[3]; nu(i) = T[w[i]^k-sum(P[l,i]*w[l]^k for l in 1:4) for k in 1:8]; N = permutedims(reduce(hcat, [x/vn(x) for x in (nu(5), nu(6), M[1], r2)]))
    W = T[w[l]^k for l in 1:4, k in 1:8]; S = gsolve(vcat(N, W), vcat(zeros(T, 4, 4), Matrix{T}(I, 4, 4))); Pn = T[sum(S[k,p]*w[j]^k for k in 1:8) for p in 1:4, j in 5:8]        # S[:,p]: element of U_8 with the value 1 at w_p and 0 at the other w
    T[q[1]*d, q[1:4]..., w[5:8]..., Pn[1,4], c, D, X][[1,2,3,4,5,6,7,8,9,10,11,12,13]], Pn
end
fixv(v, q) = (v = copy(v); v[5] = q[4]*q[7]; v)
if abspath(PROGRAM_FILE) == @__FILE__
    out = ARGS[2]; isfile(out) && error("exists"); io = open(out, "w")
    for (i, l) in enumerate(readlines(ARGS[1])); x = split(l); de = parse(Int, x[1]); q = newt(q->eq8(q, de), parse.(BigFloat, x[2:10])); q === nothing && (println(i, " does not converge"); continue); v, Pn = tov(q, de); v = fixv(v, q); e = try eq35(v, de) catch e; e isa ERRS || rethrow(); nothing end; e === nothing && (println(i, " eq35 fails"); continue)
        f = try info35(v, de) catch e; e isa ERRS || rethrow(); nothing end; println(i, " dead ", de, " P of the dead stage ", Float64(maximum(abs.(Pn[de,:]))), " eq35 ", Float64(maximum(abs.(e))), " v ", round.(Float64.(v), digits=4), " ", f === nothing ? "a, a' not real or bounds" : map(x->x isa Number ? round(x, sigdigits=2) : x, f)); flush(stdout); f === nothing || (println(io, de, " ", join(string.(v), " ")); flush(io)); end
end
