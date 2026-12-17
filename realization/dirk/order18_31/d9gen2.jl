# Is U_6(12) != 0 what allows a stage 13 of order 9?  General heads (as d9gen.jl), MODE = free (E6 = E9 = E10 = 0) or
# u6 (also: the six rows of order >= 6 dependent on T_5, i.e. U_6(12) != 0, imposed). For each head: smallest singular
# value s6 of those rows, the number of genuine stage-13 solutions of order 9 (tableauR err < 1e-9, |x| < 3, new row of A
# at relative distance > 0.1 from every earlier row, word rank 13), and for the first one the number of genuine
# stage-14 solutions of order 9 (word rank 14).     julia d9gen2.jl MODE SEED NHEAD NGRID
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
        W = hcat(V, A*V, C*V); W = W ./ sqrt.(sum(abs2, W, dims=1)); all(isfinite, W) || return -1; F = svd(W); r2 = count(F.S .> tol*F.S[1]); V = F.U[:, 1:r2]
        r2 == r && it > 1 && break; r = r2
    end
    r
end
six(Z) = [v[1:6]/sqrt(sum(abs2, v[1:6])) for v in [Z.nu[7], Z.nu[8], Z.nu[9], Z.nu[10], Z.n11, Z.n12]]
function fhead(p, mode)
    Z = endofp(p); mode == "free" && return Z.E
    F = six(Z); q = compl(hc(F[1:5]))[:, 1]; [Z.E; dot(q, F[6])]
end
function main(args)
    mode = args[1]; seed = parse(Int,args[2]); nh = parse(Int,args[3]); ng = parse(Int,args[4]); Random.seed!(seed)
    w = parse.(Float64, split(readlines("solutions_p4.txt")[1])); p0 = gp(w[24:29]; k3=.1, k4=.15); tot = [0, 0, 0]
    for h in 1:nh
        p, n = try; lm(u -> fhead(u, mode), p0 .+ (0.05+0.3*rand())*randn(12); maxit=300)[1:2]; catch; (p0, Inf); end
        n < 1e-11 || continue; Z = endofp(p); Z.d > 0 || continue
        nodes = [Z.x; Z.ev]; minimum(abs(nodes[a]-nodes[b]) for a in 1:12 for b in a+1:12) < 1e-3 && continue
        s6 = svd(hc(six(Z))).S[end]; F8 = [Z.n11, Z.n12]; z = vcat(stagezeros(F8, Vector{Float64}[], 9, ng; kfix=0.0), stagezeros(F8, Vector{Float64}[], 9, ng))
        good = []; for o in z
            abs(o[1]) > 3 && continue; B = stres(F8, Vector{Float64}[], 9, o[1], o[2])[2]; n13 = svd(Matrix(B'); full=true).V[:, end]
            r, A, err, perm = rowsfor(Z, [n13], [o[1]], [o[2]], [9]); err > 1e-9 && continue
            dup = minimum(norm(A[13,1:12]-A[m,1:12])/norm(A[13,1:12]) for m in 2:12); (dup > 0.1 && wordrank(A) == 13) && push!(good, (o, n13))
        end
        n14 = -1
        if !isempty(good)
            (o, n13) = good[1]; F14 = [Z.n11, Z.n12, n13]; z14 = vcat(stagezeros(F14, [n13], 9, ng; kfix=0.0), stagezeros(F14, [n13], 9, ng)); n14 = 0
            for o2 in z14
                abs(o2[1]) > 3 && continue; B = stres(F14, [n13], 9, o2[1], o2[2])[2]; v14 = svd(Matrix(B'); full=true).V[:, end]
                r, A, err, perm = rowsfor(Z, [n13, v14], [o[1], o2[1]], [o[2], o2[2]], [9, 9]); err > 1e-9 && continue
                dup = minimum(norm(A[14,1:13]-A[m,1:13])/norm(A[14,1:13]) for m in 2:13); (dup > 0.1 && wordrank(A) == 14) && (n14 += 1)
            end
        end
        tot[1] += 1; tot[2] += !isempty(good); tot[3] += n14 > 0
        @printf("head %d: s6 %.1e, genuine stage-13 solutions %d%s, genuine stage-14 solutions %d\n", h, s6, length(good), isempty(good) ? "" : @sprintf(" (first: x %.4f k %.2e)", good[1][1][1], good[1][1][2]), n14)
    end
    println("$mode seed $seed: heads $(tot[1]), with a genuine stage 13 of order 9: $(tot[2]), and a genuine stage 14: $(tot[3])")
end
main(ARGS_IN)
