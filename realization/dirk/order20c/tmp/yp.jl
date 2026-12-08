# yp.jl IN OUT RMIN : finishes the tree equations of 39 stages in double-double arithmetic from points w (39) of IN (yt.jl, near points); Newton's method as in yt.jl with projection in double-double arithmetic
include("../joint39.jl"); include("../dd.jl"); using Printf; BLAS.set_num_threads(1)
f64(x) = Float64.(x)
"projection to FJ39 = 0: directions from the singular value decomposition in double precision, residual in double-double"
function projd(z; it=12, tol=1e-25, S=nothing)
    n0 = Inf
    for k in 1:it
        r = f64(FJ39(z)); n = norm(r); n<tol && return z,true; (isfinite(n) && n<1 && n<3n0) || return z,false; n0 = n; S = svd(ForwardDiff.jacobian(FJ39,f64(z))); d = S.V[:,1:RJ39]*((S.U[:,1:RJ39]'*r)./S.S[1:RJ39]); norm(d)>.3 && return z,false; z = z-DD.(d)
    end
    z, norm(f64(FJ39(z)))<1e-20
end
lvd(z) = live39(z[1:28])
Qf(Q) = (b1=f64(Q.b1), eta=f64(Q.eta), t=f64(Q.t), tr=f64(Q.tr), rho=f64(Q.rho), cl=f64(Q.cl), y=f64(Q.y))
"tangent space in double-double arithmetic and the normal step"
function tangD(z); J = ForwardDiff.jacobian(FJ39,z); F = svd(f64(J);full=true); U = DD.(F.U[:,1:RJ39]); V = DD.(F.V[:,1:RJ39]); N = DD.(F.V[:,RJ39+1:end]); K = U'*J*V; N -= V*lsq(K,U'*J*N); N; end
function newtD(z; maxit=60, smax0=.15, tol=1e-18, good=z->true, pr=true)
    la = 1e-4; smax = smax0; Q = lvd(z); P = DD.(precond(Qf(Q))); v = P*raw4(z;Q=Q); D = zeros(0,0)
    for it in 1:maxit
        n = Float64(norm(v)); n<tol && return z,n,it,D
        Nt = tangD(z); DJ = P*ForwardDiff.jacobian(raw39,z)*Nt; D = f64(DJ); all(isfinite,D) || return z,n,it,D; S = svd(D); st = false; V4 = DD.(S.V); dn = la<1e-9 ? -V4*lsqv(DJ*V4,v) : nothing
        for tr in 1:16
            c = dn!==nothing && tr==1 ? dn : -DD.(S.V*((S.S./(S.S.^2 .+(la*S.S[1])^2)).*(S.U'*f64(v)))); d = Nt*c; nd = Float64(norm(d)); nd>smax && (d *= DD(smax/nd)); z2,ok = projd(z+d)
            if ok && good(z2); Q2 = lvd(z2); v2 = P*raw4(z2;Q=Q2); if all(isfinite,f64(v2)) && Float64(norm(v2))<n*(1-1e-3); z = z2; la = max(la/10,1e-16); st = true; break; end; end
            la = max(la,1e-12)*4; smax = max(smax/2,1e-9)
        end
        st || return z,n,it,D
        smax = min(4smax,smax0); Q = lvd(z); P = DD.(precond(Qf(Q))); v = P*raw4(z;Q=Q); pr && (@printf("  it %d r %.1e la %.0e |b| %.0e..%.0e sv %s\n",it,Float64(norm(v)),la,minimum(abs,f64([Q.b1;Q.eta])),maximum(abs,f64([Q.b1;Q.eta])),string(round.(S.S,sigdigits=2))); flush(stdout))
    end
    z,Float64(norm(v)),maxit,D
end
function main()
    W = [rdd.(split(l)) for l in eachline(ARGS[1])]; io = open(ARGS[2],"a")
    for (i,w) in enumerate(W)
        z,ok = projd(w); println("point ",i," projection ",ok," ",norm(f64(FJ39(z)))," r ",norm(precond(Qf(lvd(z)))*f64(raw39(z)))," nodes ",round.([leftn39(f64(z))[2];reverse(f64(lvd(z).y))],digits=3)); flush(stdout); ok || continue; a0 = sep(f64([lvd(z).cl;lvd(z).y])); good(z) = (Q = lvd(z); sep(f64([Q.cl;Q.y]))>min(1e-5,a0/10) && maximum(abs,f64(z))<30 && leftn39(f64(z))[1]>0)
        z,r,it,D = newtD(z;good=good); println("RESULT ",i," r ",r," it ",it); if r<1e-15; println(io,join(string.(z)," ")); flush(io); println("SOL ",i); end; flush(stdout)
    end
end
main()
