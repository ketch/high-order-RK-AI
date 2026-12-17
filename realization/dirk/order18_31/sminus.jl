# Left end of type S- (31 stages, order 18): Z = stages 2..9 (orders 2,3,4,5,5,6,6,7), live stages 10 (order 7,
# functional delta_x1), 11, 12, 13 (order 8, functionals of zdata).  Compared with type S of ../order18 (Z = 2..10,
# live 11..14), stage 10 of the general end is live and S's stage 11 is gone.
# Usage: julia sminus.jl SOLFILE LINE SEED NSTARTS
# Positive control: the same rank computation for S's left end (zres of ../order18/zrecS.jl) at a stored 32-stage zero.
include("smlib.jl")
using Printf, Random
# S: y (9) = a, c7, c8, c9, k10, c10, k11, k13, k14 (k12 = 0, as in build32T.jl)
insS(y) = [gp(y[1:6];k3=zero(y[1])+K3,k4=zero(y[1])+K4); y[7]; zero(y[1]); y[8:9]]
fS(u) = zres(insS(u[1:9]), zdata(u[10:15]))
# S-: y (8) = a, c7, c8, c9, k10, k11, k12, k13
insM(y) = [t6p(y[1],y[2],y[3],zero(y[1])+K3,zero(y[1])+K4); y[4]; y[5:8]]
fM(u) = zresM(insM(u[1:8]), zdata(u[9:14]))
svals(f, u) = svd(ForwardDiff.jacobian(f, u)).S
function report(name, f, u)
    r = f(u); s = svals(f, u); @printf("%s: |res| %.2e, %d numbers, %d unknowns\n  singular values %s\n", name, norm(r), length(r), length(u), join([@sprintf("%.1e",x) for x in s]," "))
end
function main()
    w = parse.(Float64, split(readlines(ARGS[1])[parse(Int,ARGS[2])])); z = w[1:23]; y = w[24:32]; seed = parse(Int,ARGS[3]); ns = parse(Int,ARGS[4])
    uS = [y; z[1:6]]; report("S at stored zero (positive control)", fS, uS)
    # rank of S's system at random points (generic rank)
    Random.seed!(seed); for i in 1:3; report("S random point $i", fS, uS .+ .05*randn(15)); end
    uM0 = [y[1:4]; y[7]; 0.0; y[8:9]; z[1:6]]
    for i in 1:3; report("S- random point $i", fM, uM0 .+ .05*randn(14)); end
    # positive control of the solver: perturb S's zero and solve again
    nconv = 0; for i in 1:20; q, n, it = lm(fS, uS .+ .02*randn(15)); n < 1e-10 && (nconv += 1); i <= 3 && @printf("S restart %d: |res| %.1e after %d its\n", i, n, it); end
    println("S restarts converged: $nconv of 20")
    # S- zeros from starts near the S data and random starts
    found = Vector{Vector{Float64}}(); best = Inf
    for i in 1:ns
        st = i <= ns÷2 ? uM0 .+ .1*randn(14) : [uM0[1:8] .+ .3*randn(8); uM0[9:14] .+ .1*randn(6)]
        q, n = try; lm(fM, st; maxit=300); catch; (st, Inf); end
        best = min(best, n)
        if n < 1e-10
            xs = q[9:12]; sep = minimum(abs(xs[a]-xs[b]) for a in 1:4 for b in a+1:4)
            push!(found, q); @printf("S- zero %d (start %d): |res| %.1e, live-node separation %.2e\n", length(found), i, n, sep); report("  S- at zero", fM, q)
            println("  u = ", join(q, " "))
        end
    end
    @printf("S-: %d zeros in %d starts, smallest residual %.2e\n", length(found), ns, best)
end
main()
