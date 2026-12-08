# n3.jl SEED SECONDS OUT ZEROS.. : Newton homotopy for the tree equations: raw4(z) = (1-s) raw4(z0) inside the zero set of fl (7 parameters, 4 equations), shortest steps in scaled variables
include("../newtS.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); rd(f) = [parse.(Float64,split(l)) for l in eachline(f)]; BLAS.set_num_threads(1)
"whitened sums with the preconditioner frozen during a step; homotopy parameter decreases the sums by the factor (1-h)"
function homot(z; maxit=400)
    Q = live(z); P = precond(Q); v = P*raw4(z;Q=Q); n0 = norm(v); h = .2; tot = 1.; hist = Float64[]
    for it in 1:maxit
        norm(v)<1e-12 && return z,norm(v),it,tot
        N = tang(fl,z,RK); D = P*ForwardDiff.jacobian(raw4,z)*N; all(isfinite,D) || return z,norm(v),it,tot; S = svd(D); S.S[4]<1e-13*S.S[1] && return z,norm(v),it,tot
        d0 = -N*(S.V*((S.U'*v)./S.S)); ok = false
        while h>1e-5
            d = h*d0; norm(d)>.25 && (h *= .25/norm(d); d = h*d0); a = proj(fl,z+d,RK); if a[2]; Q2 = trycatch(()->live(a[1])); if Q2!==nothing; v2 = P*raw4(a[1];Q=Q2); if all(isfinite,v2) && norm(v2-(1-h)*v)<.5h*norm(v); z = a[1]; Q = Q2; ok = true; break; end; end; end; h /= 2.5
        end
        ok || return z,norm(v),it,tot
        tot *= 1-h; h = min(1.,2h); P = precond(Q); v = P*raw4(z;Q=Q); maximum(abs,z)>30 && return z,norm(v),it,tot
    end
    z,norm(v),maxit,tot
end
function main()
    Z = reduce(vcat,rd.(ARGS[4:end])); t0 = time(); io = open(ARGS[3],"a"); n = 0; ns = 0; ts = Float64[]
    while time()-t0<tmax
        z = rand(rng,Z); for _ in 1:rand(rng,0:6); a = trycatch(()->(N = tang(fl,z,RK); d = N*randn(rng,size(N,2)); proj(fl,z+d*.2rand(rng)/norm(d),RK))); (a!==nothing && a[2]) && (z = a[1]); end
        z[14:15] = .4randn(rng,2); abs(minimum(abs,z[14:15]))<.02 && continue; norm(fl(z))<1e-8 || continue; n += 1; a = trycatch(()->homot(z)); a===nothing && continue; z2,r,it,tot = a; push!(ts,tot); Q = trycatch(()->live(z2)); Q===nothing && continue; b = [Q.b1;Q.eta]
        if n<=12 || r<1e-10; @printf("%s n %d t %.0f it %d r %.0e tot %.0e sep %.0e |b| %.0e..%.0e max z %.1f k3 k4 %.3g %.3g\n",r<1e-10 ? "SOL" : "run",n,time()-t0,it,r,tot,sep(allnodes(Q)),minimum(abs,b),maximum(abs,b),maximum(abs,z2),z2[14],z2[15]); r<1e-10 && println("  nodes ",round.(allnodes(Q),digits=3)); flush(stdout); end
        if r<1e-10; ns += 1; println(io,join(z2," ")); flush(io); end
    end
    println("runs ",n," solutions ",ns," tot ",round.(first(sort(ts),8),sigdigits=2))
end
main()
