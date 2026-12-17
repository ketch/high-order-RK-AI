# As d9tab.jl, but with general heads: stages 2..10 from all 12 numbers of first8/gen910! (k_3, k_4 free; E6, E9, E10 = 0),
# not only the (M)-structure of leftT.jl. Counts stage-13 solutions of order 9 that are not copies of an earlier stage.
#   julia d9gen.jl SEED NHEAD NGRID
ARGS_IN = copy(ARGS); include("d9end_lib.jl")
using Printf, Random
function endofp(p)
    nu,x,k,E = first8(p[1:9]); gen910!(nu,x,k,E,p[10],p[11],p[12]); R = right12U(ker(nu[7:10],6))
    M = R.M2; t = (M[1,1]+M[2,2])/2; d = t^2-(M[1,1]*M[2,2]-M[1,2]*M[2,1]); (nu=nu, x=x, k=k, E=E, n11=R.P[:,1], n12=R.P[:,2], P=R.P, M2=R.M2, d=d, ev=(d > 0 ? [t+sqrt(d), t-sqrt(d)] : Float64[]))
end
include("d9tab_rows.jl")
"dimension of the span of the word columns w(A,C)1 (faithfulness of the stages: n means all stages are reached)"
function wordrank(A; tol=1e-9)
    n = size(A,1); C = Diagonal(A*ones(n)); V = reshape(ones(n)/sqrt(n), n, 1); r = 1
    for it in 1:2n
        W = hcat(V, A*V, C*V); W = W ./ sqrt.(sum(abs2, W, dims=1)); F = svd(W); r2 = count(F.S .> tol*F.S[1]); V = F.U[:, 1:r2]
        r2 == r && it > 1 && break; r = r2
    end
    r
end
function main(args)
    seed = parse(Int,args[1]); nh = parse(Int,args[2]); ng = parse(Int,args[3]); Random.seed!(seed)
    w = parse.(Float64, split(readlines("solutions_p4.txt")[1])); p0 = gp(w[24:29]; k3=.1, k4=.15); fE = p -> endofp(p).E
    nh13 = 0; ngen = 0; ncopy = 0
    for h in 1:nh
        p, n = try; lm(fE, p0 .+ (0.05+0.3*rand())*randn(12); maxit=300)[1:2]; catch; (p0, Inf); end
        n < 1e-11 || continue; Z = endofp(p); Z.d > 0 || continue
        nodes = [Z.x; Z.ev]; minimum(abs(nodes[a]-nodes[b]) for a in 1:12 for b in a+1:12) < 1e-3 && continue
        F8 = [Z.n11, Z.n12]; z = vcat(stagezeros(F8, Vector{Float64}[], 9, ng; kfix=0.0), stagezeros(F8, Vector{Float64}[], 9, ng)); nh13 += 1
        for o in z
            xx, kk = o[1], o[2]; abs(xx) > 5 && continue; B = stres(F8, Vector{Float64}[], 9, xx, kk)[2]; n13 = svd(Matrix(B'); full=true).V[:, end]
            r, A, err, perm = rowsfor(Z, [n13], [xx], [kk], [9]); err > 1e-8 && continue
            dup = minimum(norm(A[13,1:12]-A[m,1:12])/norm(A[13,1:12]) for m in 2:12)
            wr = wordrank(A); wr12 = wordrank(A[1:12,1:12])
            if dup < 1e-6 || wr < 13; ncopy += 1; ncopy <= 3 && @printf("head %d: reducible: x %.6f k %.3e, row distance %.1e, word rank %d of 13 (head %d of 12)\n", h, xx, kk, dup, wr, wr12)
            else; ngen += 1; @printf("head %d: stage 13 of order 9, faithful: x %.6f k %.3e, distance to nearest row %.1e, word rank %d of 13 (head %d of 12), |A| %.1e, sv_9 %.1e\n", h, xx, kk, dup, wr, wr12, maximum(abs, A), o[4]); end
        end
    end
    println("general heads tested: $nh13; stage-13 solutions of order 9: reducible (copy or word rank < 13) $ncopy, faithful $ngen")
end
main(ARGS_IN)
