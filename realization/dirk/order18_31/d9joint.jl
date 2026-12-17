# Heads and stage 13 together: unknowns p (12 numbers of stages 2..10), x13, k13; equations E6 = E9 = E10 = 0 and the
# stage-13 condition of order 9 (4 numbers). Zeros in double precision are refined in BigFloat (minimum-norm
# Gauss-Newton); a zero counts if the residual falls below 1e-60, x13 is at least 1e-2 from the nodes of stages 1..12,
# and the head is regular: nodes of stages 1..12 distinct (1e-3) and in (-5, 5), and [(J-k)U(8) (t-x)U(8)] of rank 8.     julia d9joint.jl SEED NSTART BITS
ARGS_IN = copy(ARGS); include("d9end_lib.jl")
using Printf, Random
function endofp(p)
    nu,x,k,E = first8(p[1:9]); gen910!(nu,x,k,E,p[10],p[11],p[12]); R = right12U(ker(nu[7:10],6))
    M = R.M2; t = (M[1,1]+M[2,2])/2; d = t^2-(M[1,1]*M[2,2]-M[1,2]*M[2,1]); (nu=nu, x=x, k=k, E=E, n11=R.P[:,1], n12=R.P[:,2], P=R.P, M2=R.M2, d=d, ev=(d > 0 ? [t+sqrt(d), t-sqrt(d)] : typeof(d)[]))
end
fj(u) = (Z = endofp(u[1:12]); [Z.E; stres([Z.n11, Z.n12], Vector{eltype(u)}[], 9, u[13], u[14])[1]])
function main(args)
    seed = parse(Int,args[1]); ns = parse(Int,args[2]); bits = parse(Int,args[3]); Random.seed!(seed)
    w = parse.(Float64, split(readlines("solutions_p4.txt")[1])); p0 = gp(w[24:29]; k3=.1, k4=.15); nd = 0; ngood = 0; hist = Dict{String,Int}()
    for i in 1:ns
        u0 = [p0 .+ (0.05+0.3*rand())*randn(12); -1.0+3rand(); 0.02randn()]
        u, n = try; lm(fj, u0; maxit=400)[1:2]; catch; (u0, Inf); end
        n < 1e-10 || continue; nd += 1; Z = endofp(u[1:12]); Z.d > 0 || (hist["complex nodes 11,12"] = get(hist,"complex nodes 11,12",0)+1; continue)
        nodes = [Z.x; Z.ev]; dn = minimum(abs.(nodes .- u[13])); dn < 1e-2 && (hist["x13 at an earlier node"] = get(hist,"x13 at an earlier node",0)+1; continue)
        hsep = minimum(abs(nodes[a]-nodes[b]) for a in 1:12 for b in a+1:12); hsep < 1e-3 && (hist["two equal nodes in stages 1..12"] = get(hist,"two equal nodes in stages 1..12",0)+1; continue)
        maximum(abs, nodes) > 5 && (hist["a node of stages 1..12 outside (-5, 5)"] = get(hist,"a node of stages 1..12 outside (-5, 5)",0)+1; continue)
        sB = svd(stres([Z.n11, Z.n12], Vector{Float64}[], 9, u[13], u[14])[2]).S; sB[8] < 1e-6 && (hist["rank of B below 8 (degenerate U(8))"] = get(hist,"rank of B below 8 (degenerate U(8))",0)+1; continue)
        setprecision(BigFloat, bits); U = BigFloat.(u); best = Inf
        sing = 0.0
        try
            for it in 1:30
                r = fj(U); nr = Float64(sqrt(sum(abs2, r))); best = min(best, nr); nr < 1e-70 && break
                J = ForwardDiff.jacobian(fj, U); G = J*J'; sing = Float64(minimum(abs.(diag(qr(Float64.(G)).R)))/maximum(abs.(diag(qr(Float64.(G)).R)))); U -= J'*((G + big(1e-40)*I)\r)
            end
        catch e; hist["BigFloat Newton error"] = get(hist,"BigFloat Newton error",0)+1; continue; end
        if best > 1e-60; hist["not a zero in BigFloat"] = get(hist,"not a zero in BigFloat",0)+1; @printf("start %d: double residual %.1e, x13 %.4f k13 %.2e: BigFloat residual only %.1e (J J' relative smallest pivot %.1e)\n", i, n, u[13], u[14], best, sing); continue; end
        ngood += 1; @printf("start %d: ZERO in BigFloat (%.1e): x13 %.6f k13 %.4e, distance to earlier nodes %.1e\n  u = %s\n", i, best, Float64(U[13]), Float64(U[14]), dn, join(Float64.(U), " "))
    end
    println("seed $seed: $ns starts, $nd double zeros, $ngood true zeros away from earlier nodes; rejected: $hist")
end
main(ARGS_IN)
