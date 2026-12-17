# Checks of the true zeros of d9joint.jl (lines "u = ..." in its logs): rank of the joint Jacobian (family dimension of
# such heads with a stage 13 of order 9), regularity of the head, the 13-stage rows (tableauR error, distance of row 13
# of A to earlier rows, word rank), and genuine stages 14 of order 9.    julia d9check.jl LOGFILE...
ARGS_IN = copy(ARGS); include("d9end_lib.jl")
using Printf
function endofp(p)
    nu,x,k,E = first8(p[1:9]); gen910!(nu,x,k,E,p[10],p[11],p[12]); R = right12U(ker(nu[7:10],6))
    M = R.M2; t = (M[1,1]+M[2,2])/2; d = t^2-(M[1,1]*M[2,2]-M[1,2]*M[2,1]); (nu=nu, x=x, k=k, E=E, n11=R.P[:,1], n12=R.P[:,2], P=R.P, M2=R.M2, d=d, ev=(d > 0 ? [t+sqrt(d), t-sqrt(d)] : typeof(d)[]))
end
fj(u) = (Z = endofp(u[1:12]); [Z.E; stres([Z.n11, Z.n12], Vector{eltype(u)}[], 9, u[13], u[14])[1]])
include("d9tab_rows.jl")
function wordrank(A; tol=1e-9)
    n = size(A,1); C = Diagonal(A*ones(n)); V = reshape(ones(n)/sqrt(n), n, 1); r = 1
    for it in 1:2n
        W = hcat(V, A*V, C*V); W = W ./ sqrt.(sum(abs2, W, dims=1)); all(isfinite, W) || return -1; F = svd(W); r2 = count(F.S .> tol*F.S[1]); V = F.U[:, 1:r2]
        r2 == r && it > 1 && break; r = r2
    end
    r
end
function main(files)
    for file in files, l in eachline(file)
        occursin("u = ", l) || continue; u = parse.(Float64, split(split(l, "u = ")[2]))
        try
        J = ForwardDiff.jacobian(fj, u); all(isfinite, J) || (println(basename(file), ": Jacobian not finite"); continue); s = svd(J).S; rk = count(s .> 1e-8*s[1])
        Z = endofp(u[1:12]); nodes = [Z.x; Z.ev]; sep = minimum(abs(nodes[a]-nodes[b]) for a in 1:12 for b in a+1:12)
        x13, k13 = u[13], u[14]; B = stres([Z.n11, Z.n12], Vector{Float64}[], 9, x13, k13)[2]; all(isfinite, B) || (println("B not finite"); continue); sb = svd(B).S; n13 = svd(Matrix(B'); full=true).V[:, end]
        r, A, err, perm = rowsfor(Z, [n13], [x13], [k13], [9]); dup = minimum(norm(A[13,1:12]-A[m,1:12])/norm(A[13,1:12]) for m in 2:12)
        @printf("%s: |res| %.1e, joint Jacobian rank %d of 14 (sv %s), head node sep %.1e, nodes 11, 12: %.4f %.4f, x13 %.4f k13 %.3e, B sv_8 %.1e sv_9 %.1e, tableauR err %.1e, row distance %.1e, word rank %d of 13, max|a| %.1e\n",
            basename(file), norm(fj(u)), rk, join([@sprintf("%.0e", v) for v in s], " "), sep, Z.ev..., x13, k13, sb[8], sb[9], err, dup, wordrank(A), maximum(abs, A))
        F14 = [Z.n11, Z.n12, n13]; z14 = vcat(stagezeros(F14, [n13], 9, 10; kfix=0.0), stagezeros(F14, [n13], 9, 10)); g14 = 0
        for o in z14
            abs(o[1]) > 3 && continue; B14 = stres(F14, [n13], 9, o[1], o[2])[2]; n14 = svd(Matrix(B14'); full=true).V[:, end]
            r, A, err, perm = rowsfor(Z, [n13, n14], [x13, o[1]], [k13, o[2]], [9, 9]); err > 1e-9 && continue
            d14 = minimum(norm(A[14,1:13]-A[m,1:13])/norm(A[14,1:13]) for m in 2:13); (d14 > 0.1 && wordrank(A) == 14) || continue
            g14 += 1; g14 <= 3 && @printf("    stage 14 of order 9: x %.4f k %.3e sv_9 %.1e err %.1e row distance %.1e\n", o[1], o[2], o[4], err, d14)
        end
        @printf("    genuine stage-14 candidates (double precision): %d\n", g14)
        catch e; println(basename(file), ": error ", sprint(showerror, e)[1:min(end,120)]); end
    end
end
main(ARGS_IN)
