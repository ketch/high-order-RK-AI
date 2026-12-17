# Stage-by-stage count of the left end, built up one live stage at a time (same equations as chain.jl).
#   julia chain2.jl MODE MASK SEED NOUTER NINNER
# For each regular zero of step 1: add the live stage j = 2 with random (x_j, k_j, s_j), solve the system with stages
# 1..j by Levenberg-Marquardt (up to NINNER random tries; previous unknowns as starting values), keep the first regular
# zero (all nodes >= 1e-3 apart, live nodes in (-1, 2), Jacobian not flat), then j = 3, 4, then the equations
# s_j = F(x_j)/F(x_1) with q = (a, b). Prints the family dimension (unknowns - rank) at each level reached.
include("smlib.jl"); include("step1lib.jl"); include("chainlib.jl")
using Printf, Random
function main()
    mode = ARGS[1]; free = [c == 'f' for c in ARGS[2]]; seed = parse(Int,ARGS[3]); no = parse(Int,ARGS[4]); ni = parse(Int,ARGS[5])
    Random.seed!(seed); w = parse.(Float64, split(readlines("solutions_p4.txt")[1])); y = w[24:32]; v0 = w[1:6]
    u1 = mode == "S" ? [y[1:6]; v0[1]] : [y[1:4]; v0[1]]; f1 = u -> fstep(u, mode)[1]
    reach = zeros(Int, 5); dims = [Dict{Int,Int}() for _ in 1:5]; rej = Dict{String,Int}()
    for o in 1:no
        q, n = try; lm(f1, u1 .+ (0.02+0.3*rand())*randn(length(u1)); maxit=300)[1:2]; catch; (u1, Inf); end
        n < 1e-11 || continue; c = fstep(q, mode)[2]; minimum(abs(c[a]-c[b]) for a in 1:length(c) for b in a+1:length(c)) < 1e-3 && continue
        reach[1] += 1; s = svd(ForwardDiff.jacobian(f1, q)).S; d = length(q)-count(s .> 1e-7*s[1]); dims[1][d] = get(dims[1],d,0)+1
        for lev in 2:5
            L = min(lev, 4); withF = lev == 5; f = u -> fchain(u, mode, L, free, withF)[1]; ok = false
            for i in 1:ni
                st = copy(q); if lev <= 4; push!(st, -0.5+2*rand()); free[lev-1] && push!(st, 0.3*randn()); push!(st, randn()); else; append!(st, v0[5:6] .+ randn(2)); end
                qq, nn, it = try; lm(f, st; maxit=400); catch; (st, Inf, 0); end
                nn < 1e-11 || continue
                c = fchain(qq, mode, L, free, withF)[2]; sep = minimum(abs(c[a]-c[b]) for a in 1:length(c) for b in a+1:length(c))
                if sep < 1e-3; pr = [(a,b) for a in 1:length(c) for b in a+1:length(c) if abs(c[a]-c[b]) < 1e-3]; key = "level $lev: equal nodes $(pr)"; rej[key] = get(rej,key,0)+1; continue; end
                any(abs.(c[end-L+1:end] .- 0.5) .> 1.5) && (key = "level $lev: live node outside"; rej[key] = get(rej,key,0)+1; continue)
                s = svd(ForwardDiff.jacobian(f, qq)).S; s[1] < 1e-2 && (key = "level $lev: flat"; rej[key] = get(rej,key,0)+1; continue)
                d = length(qq)-count(s .> 1e-7*s[1]); dims[lev][d] = get(dims[lev],d,0)+1; reach[lev] += 1
                reach[lev] <= 3 && @printf("outer %d level %d: res %.1e, sep %.1e, %d unknowns, family dim %d, sv %s\n", o, lev, nn, sep, length(qq), d, join([@sprintf("%.1e",x) for x in s]," "))
                q = qq; ok = true; break
            end
            ok || break
        end
    end
    println("$mode mask $(ARGS[2]) seed $seed: regular zeros reached at levels 1..5 (5 = with F): $reach")
    for lev in 1:5; println("  level $lev: family dim => count $(dims[lev])"); end
    println("  rejected: $rej")
end
main()
