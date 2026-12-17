# Stage-by-stage count of the left end (S: 14 stages; M = S-: 13 stages) by numerical rank at zeros.
#   julia chain.jl MODE L MASK SEED NOUTER NINNER [F]
# Unknowns: those of step 1 (step1lib.jl), then for the live stages j = 2..L of order 8: node x_j, diagonal k_j (free or
# fixed at 0 by MASK, one character per stage j = 2..4) and the ratio s_j = t_j/t_1 of the functional
# n_j = delta_xj - s_j delta_x1 (zdata in ../order18/zrecS.jl uses t_j = F(x_j)). Equations: step 1, and for each stage
# (J - k_j) U7 orthogonal to n_j, U7 = kernel in tP_6 of the rows of order >= 7 before stage j (as zres / zresM).
# With the optional last argument F, also q = (a, b) and the three equations s_j = F(x_j)/F(x_1), F = J(t N q) (L = 4).
# Reported: for each regular zero (all nodes >= 1e-3 apart, live nodes in (-1,2), Jacobian not flat) the rank and the
# family dimension = unknowns - rank. Rejected zeros are counted by reason; "equal nodes [(i,j)]" lists the positions in the
# node vector (stages 1..9 (S-) or 1..10 (S), then the live stages in order) that agree to 1e-3.
include("smlib.jl"); include("step1lib.jl")
using Printf, Random
include("chainlib.jl")
function main()
    mode = ARGS[1]; L = parse(Int,ARGS[2]); free = [c == 'f' for c in ARGS[3]]; seed = parse(Int,ARGS[4]); no = parse(Int,ARGS[5]); ni = parse(Int,ARGS[6]); withF = length(ARGS) > 6
    Random.seed!(seed); w = parse.(Float64, split(readlines("solutions_p4.txt")[1])); y = w[24:32]; v0 = w[1:6]
    u1 = mode == "S" ? [y[1:6]; v0[1]] : [y[1:4]; v0[1]]; f1 = u -> fstep(u, mode)[1]; f = u -> fchain(u, mode, L, free, withF)[1]
    n1z = 0; nz = 0; dims = Dict{Int,Int}(); best = Inf; rej = Dict{String,Int}(); minsep = Float64[]
    for o in 1:no
        q1, n = try; lm(f1, u1 .+ (0.02+0.3*rand())*randn(length(u1)); maxit=300)[1:2]; catch; (u1, Inf); end
        n < 1e-11 || continue; c = fstep(q1, mode)[2]; minimum(abs(c[a]-c[b]) for a in 1:length(c) for b in a+1:length(c)) < 1e-3 && continue; n1z += 1
        for i in 1:ni
            st = copy(q1); for j in 2:L; append!(st, [-0.5+2*rand()]); free[j-1] && push!(st, 0.3*randn()); push!(st, randn()); end; withF && append!(st, v0[5:6] .+ randn(2))
            q, n, it = try; lm(f, st; maxit=400); catch; (st, Inf, 0); end
            isfinite(n) && (best = min(best, n)); n < 1e-11 || continue
            c = fchain(q, mode, L, free, withF)[2]; sep = minimum(abs(c[a]-c[b]) for a in 1:length(c) for b in a+1:length(c)); if sep < 1e-3; pr = [(a,b) for a in 1:length(c) for b in a+1:length(c) if abs(c[a]-c[b]) < 1e-3]; key = "equal nodes $(pr)"; rej[key] = get(rej,key,0)+1; continue; end; any(abs.(c[end-L+1:end] .- 0.5) .> 1.5) && (rej["live node outside (-1,2)"] = get(rej,"live node outside (-1,2)",0)+1; continue)
            s = svd(ForwardDiff.jacobian(f, q)).S; s[1] < 1e-2 && (rej["flat"] = get(rej,"flat",0)+1; continue); r = count(s .> 1e-7*s[1]); nz += 1; dims[length(q)-r] = get(dims, length(q)-r, 0)+1
            nz <= 6 && @printf("zero %d: res %.1e, sep %.1e, rank %d of %d, family dim %d, sv %s\n", nz, n, sep, r, length(q), length(q)-r, join([@sprintf("%.1e",x) for x in s]," "))
            break
        end
    end
    println("$mode L=$L mask $(ARGS[3]) F=$withF: $n1z step-1 zeros, $nz regular zeros, smallest residual $best; family dim => count: $dims; rejected zeros: $rej")
end
main()
