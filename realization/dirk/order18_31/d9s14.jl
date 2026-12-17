# Stage 14 of order 9 on top of a regular true zero of d9joint.jl (head + stage 13 of order 9): unknowns p (12), x13, k13,
# the functional n13 (9), x14, k14; equations E (3), n13 kills (J-k13)U(8), (t-x13)U(8) (12), |n13| = 1, and the
# stage-14 condition of order 9 (3 numbers). Double-precision zeros are refined in BigFloat and checked (nodes, copies,
# rank of the Jacobian).    julia d9s14.jl LOGFILE LINE_INDEX SEED NSTART BITS
ARGS_IN = copy(ARGS); include("d9end_lib.jl")
using Printf, Random
function endofp(p)
    nu,x,k,E = first8(p[1:9]); gen910!(nu,x,k,E,p[10],p[11],p[12]); R = right12U(ker(nu[7:10],6))
    M = R.M2; t = (M[1,1]+M[2,2])/2; d = t^2-(M[1,1]*M[2,2]-M[1,2]*M[2,1]); (nu=nu, x=x, k=k, E=E, n11=R.P[:,1], n12=R.P[:,2], P=R.P, M2=R.M2, d=d, ev=(d > 0 ? [t+sqrt(d), t-sqrt(d)] : typeof(d)[]))
end
include("d9tab_rows.jl")
function f14(u)
    S = eltype(u); Z = endofp(u[1:12]); x13, k13 = u[13], u[14]; n = u[15:23]; x14, k14 = u[24], u[25]
    V = ker([Z.n11[1:8], Z.n12[1:8]], 8); A13 = normcols([shift(JJ(V),V,k13) shift(TT(V),V,x13)])
    [Z.E; A13'*n; sum(abs2, n)-1; stres([Z.n11, Z.n12, n], [n], 9, x14, k14)[1]]
end
function main(args)
    file, li, seed, ns, bits = args[1], parse(Int,args[2]), parse(Int,args[3]), parse(Int,args[4]), parse(Int,args[5]); Random.seed!(seed)
    us = [parse.(Float64, split(split(l, "u = ")[2])) for l in eachline(file) if occursin("u = ", l)]; u0 = us[li]
    Z = endofp(u0[1:12]); B = stres([Z.n11, Z.n12], Vector{Float64}[], 9, u0[13], u0[14])[2]; n13 = svd(Matrix(B'); full=true).V[:, end]
    base = [u0; n13]; @printf("start point: |f| without stage 14: %.1e\n", norm(f14([base; 0.3; 0.0])[1:16]))
    nz = 0; nerr = 0; bestd = Inf; lasterr = ""
    for i in 1:ns
        st = [base .+ 1e-3*rand()*randn(23); -1.0+3rand(); 0.1randn()]
        u, n = try; lm(f14, st; maxit=400)[1:2]; catch e; nerr += 1; lasterr = sprint(showerror, e)[1:min(end,200)]; (st, Inf); end
        bestd = min(bestd, n); n < 1e-7 || continue
        Z = endofp(u[1:12]); Z.d > 0 || continue; nodes = [Z.x; Z.ev; u[13]]; dn = minimum(abs.(nodes .- u[24])); hs = minimum(abs(nodes[a]-nodes[b]) for a in 1:13 for b in a+1:13)
        (dn < 1e-2 || hs < 1e-3) && continue
        setprecision(BigFloat, bits); U = BigFloat.(u); best = Inf
        try; for it in 1:30; r = f14(U); nr = Float64(sqrt(sum(abs2, r))); best = min(best, nr); nr < 1e-70 && break; J = ForwardDiff.jacobian(f14, U); U -= J'*((J*J' + big(1e-40)*I)\r); end; catch; end
        J = ForwardDiff.jacobian(f14, u); s = svd(J).S; rk = count(s .> 1e-8*s[1])
        B14 = stres([Z.n11, Z.n12, u[15:23]], [u[15:23]], 9, u[24], u[25])[2]; n14 = svd(Matrix(B14'); full=true).V[:, end]
        r, A, err, perm = rowsfor(Z, [u[15:23], n14], [u[13], u[24]], [u[14], u[25]], [9, 9]); d14 = minimum(norm(A[14,1:13]-A[m,1:13])/norm(A[14,1:13]) for m in 2:13)
        nz += 1; @printf("start %d: double %.1e, BigFloat %.1e, x14 %.4f k14 %.3e, distance of x14 to earlier nodes %.1e, head sep %.1e, Jacobian rank %d of 25 (%d equations), tableauR err %.1e, row distance %.1e, max|a| %.1e\n",
            i, n, best, u[24], u[25], dn, hs, rk, length(f14(u)), err, d14, maximum(abs, A))
    end
    println("candidates: $nz; LM errors $nerr ($lasterr); smallest double residual $bestd")
end
main(ARGS_IN)
