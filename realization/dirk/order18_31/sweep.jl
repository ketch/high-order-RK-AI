# Random-start search for left ends of type S (14 stages, control) or S- (13 stages), with chosen diagonal entries of the
# live stages fixed at 0.   julia sweep.jl MODE MASK SEED NSTARTS OUT
#   MODE = S: unknowns a, c7, c8, c9, k10, c10, k11..k14 (free ones) | v (6);  MODE = M (S-): a, c7, c8, c9, k10..k13 (free) | v
#   MASK: one character per live diagonal entry (S: k11..k14, M: k10..k13), '0' = fixed at 0, 'f' = free.
# Starts: the stored S zero (solutions_p4.txt line 1) mapped to the unknowns, plus noise of size 0.05..0.5 (half the starts)
# or uniform random nodes in (-0.5, 1.5) (the other half).  Zeros: |res| < 1e-10; for each: singular values of the Jacobian.
include("smlib.jl")
using Printf, Random
function main()
    mode, mask, seed, ns, out = ARGS[1], ARGS[2], parse(Int,ARGS[3]), parse(Int,ARGS[4]), ARGS[5]
    isfile(out) && error("output exists")
    w = parse.(Float64, split(readlines("solutions_p4.txt")[1])); z = w[1:23]; y = w[24:32]; v0 = z[1:6]
    free = [c == 'f' for c in mask]
    if mode == "S"
        kS0 = [y[7], 0.0, y[8], y[9]]; base = [y[1:6]; kS0[free]]
        ins(u) = (kk = zeros(eltype(u),4); kk[free] = u[7:6+count(free)]; [gp(u[1:6];k3=zero(u[1])+K3,k4=zero(u[1])+K4); kk])
        f = u -> zres(ins(u[1:end-6]), zdata(u[end-5:end]))
    else
        kM0 = [y[7], 0.0, y[8], y[9]]; base = [y[1:4]; kM0[free]]
        insm(u) = (kk = zeros(eltype(u),4); kk[free] = u[5:4+count(free)]; [t6p(u[1],u[2],u[3],zero(u[1])+K3,zero(u[1])+K4); u[4]; kk])
        f = u -> zresM(insm(u[1:end-6]), zdata(u[end-5:end]))
    end
    u0 = [base; v0]; nu = length(u0); Random.seed!(seed); nz = 0; best = Inf; t0 = time()
    open(out, "w") do io
        for i in 1:ns
            st = isodd(i) ? u0 .+ (0.05+0.45*rand())*randn(nu) : [base .+ 0.3*randn(length(base)); -0.5 .+ 2*rand(4); v0[5:6] .+ randn(2)]
            q, n, it = try; lm(f, st; maxit=400); catch; (st, Inf, 0); end
            isfinite(n) && (best = min(best, n))
            if n < 1e-10
                nz += 1; s = svd(ForwardDiff.jacobian(f, q)).S; xs = q[end-5:end-2]; sep = minimum(abs(xs[a]-xs[b]) for a in 1:4 for b in a+1:4)
                rk = count(s .> 1e-8*s[1]); @printf(io, "zero %d start %d res %.1e rank %d of %d unknowns sep %.2e sv %s u %s\n", nz, i, n, rk, nu, sep, join([@sprintf("%.1e",x) for x in s]," "), join(q," ")); flush(io)
            end
        end
        @printf(io, "done: %s %s seed %d: %d zeros in %d starts, smallest residual %.2e, %.0f s\n", mode, mask, seed, nz, ns, best, time()-t0)
    end
end
main()
