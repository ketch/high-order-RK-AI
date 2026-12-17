# library part of d9end.jl (everything except the call of main)
# Ends with d_9 = 11: after the general 12-stage end (stages 2..10 of leftT.jl, stages 11, 12 of order 8 from right12U,
# as in ../order20c), the next stages must have order >= 9.  Run in a copy of ../order20c.
#   julia d9end.jl SEED NEND NGRID
# A stage s of order j with node x and diagonal entry k exists iff some functional n on tP_(j-1), orthogonal to the
# functionals N of the earlier stages of order >= j, kills (J-k)V and (t-x)V, V = U(j-1) = common kernel in tP_(j-2) of
# the functionals of the earlier stages of order >= j-1 (as stage13 in ../order20c/right.jl): rank [N (J-k)V (t-x)V] <= j-1.
# Residual: components of [N A] (A = [(J-k)V (t-x)V], columns normalized) beyond rank j-1; reported: singular values.
# Control: stage 13 of order 8 (the 13' of the stored right ends; a one-parameter set of (x, k), O18 Section 1).
# Test: stage 13 of order 9, then stage 14 of order 9.
include("leftW.jl")
using Printf, Random
"residual for a stage of order j: N = earlier functionals of order >= j, F = earlier functionals of order >= j-1.
 B = [N A]; rank B <= j-1 iff the column orthogonal to the first j-1 columns of B is orthogonal to the others."
function stres(F, N, j, x, k)
    S = typeof(x+k); V = S.(ker([f[1:j-1] for f in F], j-1)); A = normcols([shift(JJ(V),V,k) shift(TT(V),V,x)]); B = isempty(N) ? A : [S.(normcols(hc([padto(n,j) for n in N]))) A]
    q = compl(B[:, 1:j-1])[:, 1]; vec(q'*B[:, j:end]), B
end
padto(n, j) = length(n) >= j ? n[1:j] : [n; zeros(eltype(n), j-length(n))]
function endof(g)
    p = gp(g; k3=zero(g[1])+.1, k4=zero(g[1])+.15); nu,x,k,E = first8(p[1:9]); gen910!(nu,x,k,E,p[10],p[11],p[12]); R = right12U(ker(nu[7:10],6))
    M = R.M2; t = (M[1,1]+M[2,2])/2; d = t^2-(M[1,1]*M[2,2]-M[1,2]*M[2,1]); (nu=nu, x=x, E=E, n11=R.P[:,1], n12=R.P[:,2], P=R.P, M2=R.M2, d=d, ev=(d > 0 ? [t+sqrt(d), t-sqrt(d)] : Float64[]))
end
"zeros of the stage residual in (x, k) from a grid of starts; returns list of (x, k, sv_j, sv_(j+1)... )"
const BEST = Ref(Inf)
function stagezeros(F, N, j, ng; kfix=nothing)
    out = Vector{Vector{Float64}}()
    for x0 in range(-0.8, 1.8, length=ng), k0 in (kfix === nothing ? range(-0.6, 0.6, length=5) : [kfix])
        f = kfix === nothing ? (u -> stres(F, N, j, u[1], u[2])[1]) : (u -> stres(F, N, j, u[1], zero(u[1])+kfix)[1])
        u0 = kfix === nothing ? [x0, k0] : [x0]
        q, n, it = try; lm(f, u0; maxit=200, tol=1e-12); catch; (u0, Inf, 0); end
        BEST[] = min(BEST[], n); n < 1e-10 || continue; xx = q[1]; kk = kfix === nothing ? q[2] : kfix
        any(abs(xx-o[1]) < 1e-6 && abs(kk-o[2]) < 1e-6 for o in out) && continue
        s = svd(stres(F, N, j, xx, kk)[2]).S; push!(out, [xx, kk, s[j-1], s[j]])
    end
    out
end
function main()
    seed = parse(Int,ARGS[1]); ne = parse(Int,ARGS[2]); ng = parse(Int,ARGS[3]); Random.seed!(seed)
    w = parse.(Float64, split(readlines("solutions_p4.txt")[1])); g0 = w[24:29]
    fE = g -> endof(g).E[2:3]
    for e in 1:ne
        g = e == 1 ? g0 : g0 .+ 0.03*randn(6)
        g, n = try; lm(fE, g; maxit=200)[1:2]; catch; (g, Inf); end
        n < 1e-12 || continue; Z = endof(g); Z.d > 0 || (println("end $e: nodes of stages 11, 12 complex"); continue)
        nodes = [Z.x; Z.ev]; sep = minimum(abs(nodes[a]-nodes[b]) for a in 1:12 for b in a+1:12); sep < 1e-3 && continue
        @printf("end %d: E %.1e, nodes 11,12 = %.4f %.4f, node sep %.1e\n", e, n, Z.ev[1], Z.ev[2], sep)
        F7 = [Z.nu[9], Z.nu[10], Z.n11, Z.n12]; F8 = [Z.n11, Z.n12]
        BEST[] = Inf; c8 = stagezeros(F7, F8, 8, ng); @printf("  control: stage 13 of order 8: %d zeros (x, k) found (smallest residual %.1e), e.g. %s\n", length(c8), BEST[], join([@sprintf("(%.3f, %.3f)", o[1], o[2]) for o in c8[1:min(4,end)]], " "))
        # generic smallest singular values of [A] for order 9 at random (x, k)
        sv9 = [svd(stres(F8, Vector{Float64}[], 9, -0.5+2rand(), 0.6randn())[2]).S for _ in 1:3]; @printf("  order 9 at random (x,k): singular values %s\n", join([@sprintf("%.1e", s) for s in sv9[1]], " "))
        BEST[] = Inf; z9 = stagezeros(F8, Vector{Float64}[], 9, ng); b1 = BEST[]; BEST[] = Inf; z90 = stagezeros(F8, Vector{Float64}[], 9, 4ng; kfix=0.0)
        @printf("  stage 13 of order 9: %d zeros with k free (smallest residual %.1e), %d with k = 0 (%.1e)\n", length(z9), b1, length(z90), BEST[])
        for o in [z9; z90]
            xx, kk = o[1], o[2]; dn = minimum(abs.(nodes .- xx)); @printf("    x13 %.6f k13 %.6f  sv_8 %.1e sv_9 %.1e  distance to earlier nodes %.1e\n", xx, kk, o[3], o[4], dn)
            dn < 1e-3 && continue
            B = stres(F8, Vector{Float64}[], 9, xx, kk)[2]
            n13 = svd(Matrix(B'); full=true).V[:, end]
            F14 = [Z.n11, Z.n12, n13]; N14 = [n13]
            z14 = stagezeros(F14, N14, 9, ng); z140 = stagezeros(F14, N14, 9, 4ng; kfix=0.0)
            for p in [z14; z140]; dd = minimum(abs.([nodes; xx] .- p[1])); @printf("      stage 14 of order 9: x14 %.6f k14 %.6f sv_8 %.1e sv_9 %.1e dist %.1e\n", p[1], p[2], p[3], p[4], dd); end
            isempty(z14) && isempty(z140) && println("      no stage 14 of order 9")
        end
    end
end
