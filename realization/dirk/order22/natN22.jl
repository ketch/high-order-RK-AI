# natN.jl : Newton's method for a few equations g = 0 (tree equations) on the zero set of F (rank rk) in double-double arithmetic.
# Steps are accepted by the size of the simplified Newton correction (affine invariant, Deuflhard), not by the residual: the equations are scaled very differently, and residual tests stop in narrow curved valleys.
const PTOL = Ref(1e-22)          # tolerance of the projection; changed against ../order20c/natN.jl (1e-24): the residuals of FJ47 have larger rounding errors
using Printf; @isdefined(DD) || include("dd.jl")
f64(x) = Float64.(x)
ddir(f, z, N) = ForwardDiff.jacobian(c->f(z+N*c),zeros(DD,size(N,2)))
"a trial point with complex nodes is a rejected step"
tryD(f) = try; f(); catch e; e isa DomainError || rethrow(); nothing; end
"projection: pseudoinverse in double precision (kept as long as it contracts), residual in double-double"
function pinvF(F, z, rk); S = svd(ForwardDiff.jacobian(F,f64(z));full=true); (U=S.U[:,1:rk], s=S.S[1:rk], V=S.V[:,1:rk], N=S.V[:,rk+1:end]); end
app(G, r) = G.V*((G.U'*r)./G.s)
const PTR = Ref(false)
"projection; the corrections (not the residuals, which are scaled very differently) must become smaller; the pseudoinverse is renewed when they do not contract by a factor 4"
function projD(F, z, rk, G; tol=PTOL[], smax=.3)
    no = Inf; up = 0; nd = Inf
    for it in 1:30
        r = tryD(()->f64(F(z))); r===nothing && return z,false,G; n = norm(r); isfinite(n) || return z,false,G; n<tol && return z,true,G; d = app(G,r); nd = norm(d); PTR[] && @printf("      proj it %d residual %.1e correction %.1e\n",it,n,nd)
        if nd>.25no; nd<1e-17 && return z,n<1e3tol,G; G2 = tryD(()->pinvF(F,z,rk)); G2===nothing && return z,false,G; G = G2; d = app(G,r); nd = norm(d); nd>no && (up += 1; up>2 && return z,false,G); end
        (isfinite(nd) && nd<=smax) || return z,false,G; no = nd; z = z-DD.(d)
    end
    r = tryD(()->f64(F(z))); z,r!==nothing && norm(r)<1e3tol,G
end
"tangent space: double precision, then corrected"
function tangDD(F, z, rk); G = pinvF(F,z,rk); N = DD.(G.N); for _ in 1:3; R = f64(ddir(F,z,N)); maximum(abs,R)<1e-24 && break; N -= DD.(app(G,R)); end; N,G; end
"c = -D^+ v (row scaled)"
function pin(D, sc); Ds = sc.*D; S = svd(f64(Ds)); V = DD.(S.V); K = Ds*V; (S.S, v->-(V*lsqv(K,sc.*v))); end
function natnewt(F, g, z, rk; maxit=60, smax=.15, tol=1e-13, good=z->true, pr=false, lmin=1e-5, cmax=Inf, tmax=Inf)
    t0 = time(); z,ok,G = projD(F,z,rk,pinvF(F,z,rk)); ok || return z,Inf,0,Float64[]; v = g(z); la = 1.; ss = Float64[]; nc = Inf
    for it in 1:maxit
        N,G = tangDD(F,z,rk); D = ddir(g,z,N); all(isfinite,f64(D)) || return z,Inf,it,ss; sc = [1/sqrt(sum(abs2,D[i,:])) for i in axes(D,1)]; ss,P = pin(D,sc); c = P(v); nc = Float64(norm(c)); pr && (@printf("  it %d |c| %.2e la %.1e sv %s\n",it,nc,la,string(round.(ss,sigdigits=2))); flush(stdout))
        nc<tol && return z,nc,it,ss; (isfinite(nc) && nc<cmax && time()-t0<tmax) || return z,nc,it,ss; la = min(1.,2la,smax/nc); st = false
        while la*nc>1e-16 && la>lmin*min(1,smax/nc)
            z2,ok,G2 = projD(F,z+N*(DD(la)*c),rk,G); if ok && good(z2); v2 = tryD(()->g(z2)); if v2!==nothing && all(isfinite,f64(v2)); c2 = Float64(norm(P(v2)+DD(la-1)*c)); n2 = Float64(norm(P(v2))); if n2<(1-la/4)*nc; z = z2; v = v2; G = G2; st = true; la = min(1.,la*clamp(nc*la/(2c2+1e-300),.5,4.)); break; end; end; end
            la /= 3
        end
        st || return z,nc,it,ss
    end
    z,nc,maxit,ss
end
"""natnewt with another norm in the tangent space: |c|^2+|d phi(c)|^2, where phi(z) are features that should change slowly along a step (logarithms of weights and of node distances).  The Newton correction is the shortest one in this norm, and the step test uses it too."""
function natmet(F, g, phi, z, rk; maxit=60, smax=.5, tol=1e-13, good=z->true, pr=false, lmin=1e-5, cmax=Inf, tmax=Inf, hook=z->nothing)
    t0 = time(); hook(z); z,ok,G = projD(F,z,rk,pinvF(F,z,rk)); ok || return z,Inf,0,Float64[]; v = g(z); la = 1.; ss = Float64[]; nc = Inf; h = Float64[]
    for it in 1:maxit
        hook(z)          # renews normalizations of F
        N,G = tangDD(F,z,rk); Nf = f64(N); zf = f64(z); E = ForwardDiff.jacobian(c->phi(zf+Nf*c),zeros(size(N,2))); all(isfinite,E) || return z,Inf,it,ss; Li = inv(cholesky(Symmetric(E'*E+I)).U); N = N*DD.(Li)
        D = ddir(g,z,N); all(isfinite,f64(D)) || return z,Inf,it,ss; sc = [1/sqrt(sum(abs2,D[i,:])) for i in axes(D,1)]; ss,P = pin(D,sc); c = P(v); nc = Float64(norm(c)); push!(h,nc); pr && (@printf("  it %d |c| %.2e la %.1e sv %s\n",it,nc,la,string(round.(ss,sigdigits=2))); flush(stdout))
        nc<tol && return z,nc,it,ss; (isfinite(nc) && nc<cmax && time()-t0<tmax) || return z,nc,it,ss; length(h)>12 && nc>.9h[end-12] && return z,nc,it,ss; la = min(1.,2la,smax/nc); st = false
        while la*nc>1e-16 && la>lmin*min(1,smax/nc)
            z2,ok,G2 = projD(F,z+N*(DD(la)*c),rk,G); if ok && good(z2); v2 = tryD(()->g(z2)); if v2!==nothing && all(isfinite,f64(v2)); c2 = Float64(norm(P(v2)+DD(la-1)*c)); n2 = Float64(norm(P(v2))); if n2<(1-la/4)*nc; z = z2; v = v2; G = G2; st = true; la = min(1.,la*clamp(nc*la/(2c2+1e-300),.5,4.)); break; end; end; end
            la /= 3
        end
        st || return z,nc,it,ss
    end
    z,nc,maxit,ss
end
