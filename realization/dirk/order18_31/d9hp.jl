# High-precision check of the stage-13 curves of d9gen2.jl: replay the head (MODE free, SEED, HEAD), refine E6 = E9 = E10 = 0
# in BigFloat (minimum-norm Gauss-Newton), then for several x13 solve the stage-13 order-9 condition for k13 alone
# (Gauss-Newton, 4 equations) and print the residual: about 1e-70 means a true zero at this x13 (a curve of stages);
# a residual that stalls far above means the double-precision zeros were not zeros.   julia d9hp.jl SEED HEAD BITS
ARGS_IN = copy(ARGS); include("d9end_lib.jl")
using Printf, Random
function endofp(p)
    nu,x,k,E = first8(p[1:9]); gen910!(nu,x,k,E,p[10],p[11],p[12]); R = right12U(ker(nu[7:10],6)); (nu=nu, x=x, E=E, n11=R.P[:,1], n12=R.P[:,2], M2=R.M2)
end
function gnk(f, k, it)
    best = Inf; for _ in 1:it
        r = f([k]); n = sqrt(sum(abs2, r)); best = min(best, Float64(n)); J = ForwardDiff.jacobian(f, [k]); k -= sum(J[:,1].*r)/sum(abs2, J[:,1]); end
    k, best
end
function main(args)
    seed = parse(Int,args[1]); H = parse(Int,args[2]); bits = parse(Int,args[3]); u6 = length(args) > 3; Random.seed!(seed)
    w = parse.(Float64, split(readlines("solutions_p4.txt")[1])); p0 = gp(w[24:29]; k3=.1, k4=.15)
    six(Z) = [v[1:6]/sqrt(sum(abs2, v[1:6])) for v in [Z.nu[7], Z.nu[8], Z.nu[9], Z.nu[10], Z.n11, Z.n12]]
    fE = p -> (Z = endofp(p); u6 || return Z.E; F = six(Z); q = compl(hc(F[1:5]))[:, 1]; [Z.E; dot(q, F[6])])
    p = p0; for h in 1:H; p, n = try; lm(fE, p0 .+ (0.05+0.3*rand())*randn(12); maxit=300)[1:2]; catch; (p0, Inf); end; end
    setprecision(BigFloat, bits); P = BigFloat.(p)
    for it in 1:40
        r = fE(P); n = sqrt(sum(abs2, r)); n < BigFloat(2)^(-0.9bits) && break
        J = ForwardDiff.jacobian(fE, P); P -= J'*((J*J')\r)
    end
    @printf("head: |E| in BigFloat %.1e (double start %.1e)\n", Float64(sqrt(sum(abs2, fE(P)))), sqrt(sum(abs2, fE(p))))
    Zd = endofp(p); ZB = endofp(P); F8d = [Zd.n11, Zd.n12]; F8B = [ZB.n11, ZB.n12]
    # controls: (1) order 8 at x13 = -1 and x13 = 0.5 (a curve of true solutions exists, ../order20c/right.jl stage13);
    # (2) order 9 at x13 = c_11, c_12 (k = 0: copies of stages 11, 12, true but reducible solutions)
    F7B = [ZB.nu[9], ZB.nu[10], ZB.n11, ZB.n12]
    for x in (-1.0, 0.5)
        f8 = u -> stres(F7B, F8B, 8, zero(u[1])+BigFloat(x), u[1])[1]; best = (Inf, big(0.0))
        for k0 in (-0.3, -0.1, 0.0, 0.1, 0.3); kB, rB = gnk(f8, BigFloat(k0), 60); rB < best[1] && (best = (rB, kB)); end
        @printf("  control, order 8 at x13 %+.2f: k %+.6e, smallest residual %.1e\n", x, Float64(best[2]), best[1])
    end
    M = ZB.M2; tr = (M[1,1]+M[2,2])/2; dd = tr^2-(M[1,1]*M[2,2]-M[1,2]*M[2,1])
    if dd > 0
        for c in (tr+sqrt(dd), tr-sqrt(dd))
            f9 = u -> stres(F8B, Vector{BigFloat}[], 9, c+zero(u[1]), u[1])[1]; kB, rB = gnk(f9, big(1e-3), 60)
            @printf("  control, order 9 at x13 = %.6f (node of stage 11 or 12): k %+.3e, smallest residual %.1e\n", Float64(c), Float64(kB), rB)
        end
    end
    for x in (-1.5, -1.0, -0.5, 0.3, 1.5, 2.5)
        fd = u -> stres(F8d, Vector{Float64}[], 9, zero(u[1])+x, u[1])[1]
        best = (Inf, 0.0); for k0 in (-0.01, -0.001, 0.0, 0.001, 0.01); q, r, it = try; lm(fd, [k0]; maxit=200, tol=1e-15); catch; ([k0], Inf, 0); end; r < best[1] && (best = (r, q[1])); end
        fB = u -> stres(F8B, Vector{BigFloat}[], 9, zero(u[1])+BigFloat(x), u[1])[1]
        kB, rB = gnk(fB, BigFloat(best[2]), 60)
        @printf("  x13 %+.2f: double: k %+.6e residual %.1e;  BigFloat (%d bits): k %+.6e, smallest residual %.1e\n", x, best[2], best[1], bits, Float64(kB), rB)
    end
end
main(ARGS_IN)
