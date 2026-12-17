# Follow-up of d9gen.jl for one head (same seed and head number): U_6(12), the curve of stage-13 solutions of order 9
# (for each x, k by Levenberg-Marquardt), and stage 14 of order 9 after a point of that curve.
#   julia d9curve.jl SEED HEAD NGRID
ARGS_IN = copy(ARGS); include("d9end_lib.jl")
using Printf, Random
function endofp(p)
    nu,x,k,E = first8(p[1:9]); gen910!(nu,x,k,E,p[10],p[11],p[12]); R = right12U(ker(nu[7:10],6))
    M = R.M2; t = (M[1,1]+M[2,2])/2; d = t^2-(M[1,1]*M[2,2]-M[1,2]*M[2,1]); (nu=nu, x=x, k=k, E=E, n11=R.P[:,1], n12=R.P[:,2], P=R.P, M2=R.M2, d=d, ev=(d > 0 ? [t+sqrt(d), t-sqrt(d)] : Float64[]))
end
include("d9tab_rows.jl")
function wordrank(A; tol=1e-9)
    n = size(A,1); C = Diagonal(A*ones(n)); V = reshape(ones(n)/sqrt(n), n, 1); r = 1
    for it in 1:2n
        W = hcat(V, A*V, C*V); W = W ./ sqrt.(sum(abs2, W, dims=1)); F = svd(W); r2 = count(F.S .> tol*F.S[1]); V = F.U[:, 1:r2]
        r2 == r && it > 1 && break; r = r2
    end
    r
end
function main(args)
    seed = parse(Int,args[1]); H = parse(Int,args[2]); ng = parse(Int,args[3]); Random.seed!(seed)
    w = parse.(Float64, split(readlines("solutions_p4.txt")[1])); p0 = gp(w[24:29]; k3=.1, k4=.15); fE = p -> endofp(p).E
    p = p0; n = Inf
    for h in 1:H; p, n = try; lm(fE, p0 .+ (0.05+0.3*rand())*randn(12); maxit=300)[1:2]; catch; (p0, Inf); end; end
    Z = endofp(p); @printf("head %d: |E| %.1e, nodes %s | %s\n", H, n, join([@sprintf("%.4f", v) for v in Z.x], " "), join([@sprintf("%.4f", v) for v in Z.ev], " "))
    println("head p = ", join(p, " "))
    s6 = svd(hc([v[1:6]/norm(v[1:6]) for v in [Z.nu[7], Z.nu[8], Z.nu[9], Z.nu[10], Z.n11, Z.n12]])).S; @printf("rows of order >= 6 on T_5: singular values %s\n", join([@sprintf("%.1e", v) for v in s6], " "))
    s7 = svd(hc([v[1:7]/norm(v[1:7]) for v in [Z.nu[9], Z.nu[10], Z.n11, Z.n12]])).S; @printf("rows of order >= 7 on T_6: singular values %s\n", join([@sprintf("%.1e", v) for v in s7], " "))
    F8 = [Z.n11, Z.n12]
    for xx in range(-1.5, 2.5, length=17)
        best = (Inf, 0.0); for k0 in (-0.01, -0.001, 0.0, 0.001, 0.01)
            f = u -> stres(F8, Vector{Float64}[], 9, zero(u[1])+xx, u[1])[1]; q, r, it = try; lm(f, [k0]; maxit=200, tol=1e-15); catch; ([k0], Inf, 0); end; r < best[1] && (best = (r, q[1])); end
        B = stres(F8, Vector{Float64}[], 9, xx, best[2])[2]; s = svd(B).S; n13 = svd(Matrix(B'); full=true).V[:, end]
        r, A, err, perm = rowsfor(Z, [n13], [xx], [best[2]], [9]); dup = minimum(norm(A[13,1:12]-A[m,1:12])/norm(A[13,1:12]) for m in 2:12)
        @printf("  x13 %+.3f: best k %+.4e residual %.1e (sv_8 %.1e sv_9 %.1e), tableauR err %.1e, row distance %.1e, word rank %d\n", xx, best[2], best[1], s[8], s[9], err, dup, wordrank(A))
        if xx == range(-1.5, 2.5, length=17)[3] && best[1] < 1e-12
            F14 = [Z.n11, Z.n12, n13]; z14 = vcat(stagezeros(F14, [n13], 9, ng; kfix=0.0), stagezeros(F14, [n13], 9, ng))
            for o in z14
                abs(o[1]) > 5 && continue; B = stres(F14, [n13], 9, o[1], o[2])[2]; n14 = svd(Matrix(B'); full=true).V[:, end]
                r, A, err, perm = rowsfor(Z, [n13, n14], [xx, o[1]], [best[2], o[2]], [9, 9]); dup = minimum(norm(A[14,1:13]-A[m,1:13])/norm(A[14,1:13]) for m in 2:13)
                @printf("      stage 14 (order 9): x %.6f k %.3e sv_9 %.1e, err %.1e, row distance %.1e, word rank %d of 14\n", o[1], o[2], o[4], err, dup, wordrank(A))
            end
            isempty(z14) && println("      no stage 14 of order 9 found")
        end
    end
end
main(ARGS_IN)
