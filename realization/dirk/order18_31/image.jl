# Dimension of a family of left ends at its zeros and of its image in the visible data v = (x1..x4, a, b).
#   julia image.jl MODE MASK ZEROFILE [MAXLINES] [SEPTOL]: zeros with two equal nodes (distance < SEPTOL, default 1e-3) among all left nodes are skipped   (MODE, MASK as in sweep.jl; ZEROFILE = output of sweep.jl)
# Tangent space = numerical kernel of the Jacobian (relative threshold 1e-7); image = its projection to the last 6 unknowns.
include("smlib.jl")
using Printf
function main()
    mode, mask, file = ARGS[1], ARGS[2], ARGS[3]; mx = length(ARGS) > 3 ? parse(Int,ARGS[4]) : 50; free = [c == 'f' for c in mask]
    if mode == "S"
        ins(u) = (kk = zeros(eltype(u),4); kk[free] = u[7:6+count(free)]; [gp(u[1:6];k3=zero(u[1])+K3,k4=zero(u[1])+K4); kk])
        f = u -> zres(ins(u[1:end-6]), zdata(u[end-5:end])); nodes = u -> (p = ins(u[1:end-6]); [first8(p[1:9])[2]; p[10]; p[12]; u[end-5:end-2]])
    else
        insm(u) = (kk = zeros(eltype(u),4); kk[free] = u[5:4+count(free)]; [t6p(u[1],u[2],u[3],zero(u[1])+K3,zero(u[1])+K4); u[4]; kk])
        f = u -> zresM(insm(u[1:end-6]), zdata(u[end-5:end])); nodes = u -> (p = insm(u[1:end-6]); [first8(p[1:9])[2]; p[10]; u[end-5:end-2]])
    end
    tol = length(ARGS) > 4 ? parse(Float64, ARGS[5]) : 1e-3
    n = 0
    for l in eachline(file)
        startswith(l, "zero") || continue; n += 1; n > mx && break
        q = parse.(Float64, split(split(l, " u ")[2])); J = ForwardDiff.jacobian(f, q); F = svd(J; full=true); s = F.S; r = count(s .> 1e-7*s[1])
        N = F.V[:, r+1:end]; sv = size(N,2) == 0 ? Float64[] : svd(N[end-5:end, :]).S; d = count(sv .> 1e-6)
        xs = q[end-5:end-2]; c = nodes(q); sep = minimum(abs(c[a]-c[b]) for a in 1:length(c) for b in a+1:length(c)); sep < tol && continue
        @printf("zero %d: |res| %.1e, rank %d, family dim %d, image dim in v %d, live nodes %s, all-node sep %.1e, sv gap %.1e / %.1e\n", n, norm(f(q)), r, length(q)-r, d, join([@sprintf("%.3f",x) for x in xs]," "), sep, s[r], r < length(s) ? s[r+1] : 0.0)
    end
end
main()
