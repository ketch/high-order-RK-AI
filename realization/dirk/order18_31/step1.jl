# Stage-wise count, step 1: the stages of weight 0 and the first live stage (order 7, functional delta_x1).
#   julia step1.jl MODE SEED NSTARTS     MODE = S (stages 2..10 in Z, unknowns a, c7, c8, c9, k10, c10, x1)
#                                         MODE = M (S-: stages 2..9 in Z, unknowns a, c7, c8, c9, x1)
# Condition of the live stage: (J - k) U6 is orthogonal to delta_x1 for some k, i.e. the functionals u -> u(x1) and
# u -> (Ju)(x1) on U6 = U(6) of the stages of weight 0 are proportional (S: U6 has dimension 2, one equation;
# S-: dimension 3, two equations). Residuals are scale-free. Zeros with two equal nodes (distance < 1e-3) are rejected.
include("smlib.jl")
using Printf, Random
include("step1lib.jl")
function main()
    mode = ARGS[1]; seed = parse(Int,ARGS[2]); ns = parse(Int,ARGS[3]); Random.seed!(seed)
    w = parse.(Float64, split(readlines("solutions_p4.txt")[1])); y = w[24:32]; x1 = w[1]
    u0 = mode == "S" ? [y[1:6]; x1] : [y[1:4]; x1]; f = u -> fstep(u, mode)[1]
    @printf("%s at the stored S data: residuals %s\n", mode, join([@sprintf("%.1e",r) for r in f(u0)]," "))
    nz = 0; ranks = Dict{Int,Int}()
    for i in 1:ns
        st = isodd(i) ? u0 .+ (0.02+0.3*rand())*randn(length(u0)) : [u0[1:end-1] .+ 0.3*randn(length(u0)-1); -0.5+2*rand()]
        q, n, it = try; lm(f, st; maxit=300); catch; (st, Inf, 0); end
        n < 1e-11 || continue
        c = fstep(q, mode)[2]; sep = minimum(abs(c[a]-c[b]) for a in 1:length(c) for b in a+1:length(c)); sep < 1e-3 && continue
        s = svd(ForwardDiff.jacobian(f, q)).S; r = count(s .> 1e-7*s[1]); ranks[r] = get(ranks, r, 0)+1; nz += 1
        nz <= 12 && @printf("zero %d (start %d): res %.1e, node sep %.2e, rank %d of %d unknowns, sv %s\n", nz, i, n, sep, r, length(q), join([@sprintf("%.1e",x) for x in s]," "))
    end
    println("$mode: $nz regular zeros in $ns starts; ranks (rank => count): $ranks")
end
main()
