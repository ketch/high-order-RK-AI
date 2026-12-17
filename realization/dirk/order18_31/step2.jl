# Stage-wise count, step 2: whole left end (S: 14 stages, control; M = S-: 13 stages), started from regular zeros of
# step 1 (stages of weight 0 and the first live stage) with random values for the rest (x2, x3, x4, q, diagonal entries).
#   julia step2.jl MODE MASK SEED NOUTER NINNER     (MASK as in sweep.jl; S needs f0ff = option I of ../order18)
# A zero is kept if |res| < 1e-11, all nodes of the left end differ by >= 1e-3, the live nodes lie in (-1, 2), and the
# largest singular value of the Jacobian is >= 1e-2 (rejects the flat degenerate zeros found by sweep.jl).
include("smlib.jl"); include("step1lib.jl")
using Printf, Random
function main()
    mode, mask, seed, no, ni = ARGS[1], ARGS[2], parse(Int,ARGS[3]), parse(Int,ARGS[4]), parse(Int,ARGS[5]); Random.seed!(seed); free = [c == 'f' for c in mask]; nk = count(free)
    w = parse.(Float64, split(readlines("solutions_p4.txt")[1])); y = w[24:32]; v0 = w[1:6]
    if mode == "S"
        ins(u) = (kk = zeros(eltype(u),4); kk[free] = u[7:6+nk]; [gp(u[1:6];k3=zero(u[1])+K3,k4=zero(u[1])+K4); kk])
        f = u -> zres(ins(u[1:end-6]), zdata(u[end-5:end])); nodes = u -> (p = ins(u[1:end-6]); [first8(p[1:9])[2]; p[10]; p[12]; u[end-5:end-2]]); u1 = [y[1:6]; v0[1]]; nz1 = 6
    else
        insm(u) = (kk = zeros(eltype(u),4); kk[free] = u[5:4+nk]; [t6p(u[1],u[2],u[3],zero(u[1])+K3,zero(u[1])+K4); u[4]; kk])
        f = u -> zresM(insm(u[1:end-6]), zdata(u[end-5:end])); nodes = u -> (p = insm(u[1:end-6]); [first8(p[1:9])[2]; p[10]; u[end-5:end-2]]); u1 = [y[1:4]; v0[1]]; nz1 = 4
    end
    f1 = u -> fstep(u, mode)[1]; nz = 0; dims = Dict{Tuple{Int,Int},Int}(); n1 = 0; best = Inf
    for o in 1:no
        q1, n = try; lm(f1, u1 .+ (0.02+0.3*rand())*randn(length(u1)); maxit=300)[1:2]; catch; (u1, Inf); end
        n < 1e-11 || continue; c = fstep(q1, mode)[2]; minimum(abs(c[a]-c[b]) for a in 1:length(c) for b in a+1:length(c)) < 1e-3 && continue; n1 += 1
        for i in 1:ni
            st = [q1[1:nz1]; 0.3*randn(nk); q1[end]; -0.5 .+ 2*rand(3); v0[5:6] .+ randn(2)]
            q, n, it = try; lm(f, st; maxit=400); catch; (st, Inf, 0); end
            isfinite(n) && (best = min(best, n)); n < 1e-11 || continue
            c = nodes(q); sep = minimum(abs(c[a]-c[b]) for a in 1:length(c) for b in a+1:length(c)); xs = q[end-5:end-2]
            (sep < 1e-3 || any(abs.(xs .- 0.5) .> 1.5)) && continue
            J = ForwardDiff.jacobian(f, q); F = svd(J; full=true); s = F.S; s[1] < 1e-2 && continue
            r = count(s .> 1e-7*s[1]); N = F.V[:, r+1:end]; d = size(N,2) == 0 ? 0 : count(svd(N[end-5:end,:]).S .> 1e-6)
            nz += 1; dims[(length(q)-r, d)] = get(dims, (length(q)-r, d), 0)+1
            nz <= 15 && @printf("zero %d (outer %d): res %.1e, node sep %.2e, rank %d of %d, family dim %d, image dim %d, sv %s\n  u %s\n", nz, o, n, sep, r, length(q), length(q)-r, d, join([@sprintf("%.1e",x) for x in s]," "), join(q," "))
        end
    end
    println("$mode $mask: $n1 step-1 zeros, $nz regular whole-end zeros, smallest residual $best; (family dim, image dim) => count: $dims")
end
main()
