# Are the stage-13 (and stage-14) solutions of order 9 at repeated nodes genuine stages?  Build the rows of the first
# 13 (14) stages with tableauR (../order20c/fullS.jl) and report its consistency error and the singular values of the
# relative distance of the new row of A to the nearest earlier row of A (0 = a copy of an earlier stage, reducible).   julia d9tab.jl SEED NEND NGRID
ARGS_IN = copy(ARGS); include("d9end_lib.jl")
using Printf, Random
include("d9tab_rows.jl")
function main(args)
    seed = parse(Int,args[1]); ne = parse(Int,args[2]); ng = parse(Int,args[3]); Random.seed!(seed)
    w = parse.(Float64, split(readlines("solutions_p4.txt")[1])); g0 = w[24:29]; fE = g -> endof(g).E[2:3]
    for e in 1:ne
        g = e == 1 ? g0 : g0 .+ 0.03*randn(6); g, n = try; lm(fE, g; maxit=200)[1:2]; catch; (g, Inf); end
        n < 1e-12 || continue; Z0 = endof(g); Z0.d > 0 || continue
        p = gp(g; k3=.1, k4=.15); nu,x,k,E = first8(p[1:9]); gen910!(nu,x,k,E,p[10],p[11],p[12]); Z = merge(Z0, (k=k,))
        r12, A12, err12, _ = rowsfor(Z, Vector{Float64}[], Float64[], Float64[], Int[]); s12 = svd(r12).S
        @printf("end %d: c11, c12 = %.5f %.5f; 12 rows: err %.1e, smallest sv of the row matrix %.1e\n", e, Z.ev[1], Z.ev[2], err12, s12[end])
        F8 = [Z.n11, Z.n12]; z = vcat(stagezeros(F8, Vector{Float64}[], 9, ng; kfix=0.0), stagezeros(F8, Vector{Float64}[], 9, ng))
        for o in z
            xx, kk = o[1], o[2]; abs(xx) > 5 && continue; B = stres(F8, Vector{Float64}[], 9, xx, kk)[2]; n13 = svd(Matrix(B'); full=true).V[:, end]
            r, A, err, perm = rowsfor(Z, [n13], [xx], [kk], [9]); s = svd(r).S
            dup = minimum(norm(A[13,1:12]-A[m,1:12])/norm(A[13,1:12]) for m in 2:12); mi = argmin([norm(A[13,1:12]-A[m,1:12]) for m in 2:12])+1
            @printf("  stage 13 (order 9): x %.6f k %.2e: tableauR err %.1e, |A| %.1e; row 13 vs nearest earlier row %d: relative distance %.1e\n", xx, kk, err, maximum(abs, A), mi, dup)
            # stage 14 of order 9
            F14 = [Z.n11, Z.n12, n13]; z14 = vcat(stagezeros(F14, [n13], 9, ng; kfix=0.0), stagezeros(F14, [n13], 9, ng))
            for p14 in z14
                abs(p14[1]) > 5 && continue; B = stres(F14, [n13], 9, p14[1], p14[2])[2]; n14 = svd(Matrix(B'); full=true).V[:, end]
                r, A, err, perm = rowsfor(Z, [n13, n14], [xx, p14[1]], [kk, p14[2]], [9, 9]); s = svd(r).S
                dup = minimum(norm(A[14,1:13]-A[m,1:13])/norm(A[14,1:13]) for m in 2:13); mi = argmin([norm(A[14,1:13]-A[m,1:13]) for m in 2:13])+1
                @printf("     stage 14 (order 9): x %.6f k %.2e: err %.1e; row 14 vs nearest earlier row %d: relative distance %.1e\n", p14[1], p14[2], err, mi, dup)
            end
        end
    end
end
main(ARGS_IN)
