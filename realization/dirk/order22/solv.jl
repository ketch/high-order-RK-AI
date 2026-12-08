# solv.jl : Newton's method for an underdetermined system of known rank (natF of op21.jl, but rows that are nearly zero are not scaled up: the systems here have redundant rows), projection, starts for Fp (peel22.jl)
@isdefined(Fp) || include("peel22.jl"); @isdefined(critV) || include("visY.jl")
"groups of rows with a common scaling: flag (3), rank (4), 20', 19', eigenvectors, 16', criteria (2) | left end: E (4), eight others"
const BLK = [[i:i for i in 1:3];[4:7,8:27,28:47,48:56,57:65,66:83];[84:84,85:85,86:89];[i:i for i in 90:97]]
"pseudoinverse data of the Jacobian"
function pinvJ(f, q, rk); J = ForwardDiff.jacobian(f,q); all(isfinite,J) || return nothing; nr = [norm(J[i,:]) for i in axes(J,1)]; sc = zeros(length(nr)); for b in (length(nr)>=85 ? BLK : (1:length(nr),)); b = intersect(b,eachindex(nr)); isempty(b) || (sc[b] .= 1/maximum(nr[b])); end; F = svd(sc.*J;full=true); (P=r->-F.V[:,1:rk]*((F.U[:,1:rk]'*(sc.*r))./F.S[1:rk]), S=F.S, N=F.V[:,rk+1:end]); end
"steps are accepted by the size of the simplified correction"
function natP(f, q, rk; maxit=60, smax=.3, tol=1e-11, big=60., cmax=1e6, ok=q->true)
    r = f(q); la = 1.; nc = Inf
    for it in 1:maxit
        G = pinvJ(f,q,rk); G===nothing && return q,Inf,it; c = G.P(r); nc = norm(c); nc<tol && return q,nc,it; (isfinite(nc) && nc<cmax) || return q,nc,it; la = min(1.,la,smax/nc); st = false
        while la*nc>1e-13 && la>1e-4*min(1,smax/nc)
            q2 = q+la*c; if maximum(abs,q2)<big && ok(q2); r2 = f(q2); if all(isfinite,r2); c2 = G.P(r2); if norm(c2)<(1-la/4)*nc; q = q2; r = r2; st = true; d = norm(c2+(la-1)*c); la = min(1.,la*clamp(nc*la/(2d+1e-300),.5,4.)); break; end; end; end
            la /= 2.5
        end
        st || return q,nc,it
    end
    q,nc,maxit
end
"projection by a few Newton steps; tangent space in N"
function projP(f, q, rk; it=8, smax=.3, tol=1e-9); no = Inf; for _ in 1:it; G = pinvJ(f,q,rk); G===nothing && return nothing; c = G.P(f(q)); n = norm(c); (isfinite(n) && n<min(smax,2no)) || return nothing; q = q+c; n<tol && return (q=q,N=G.N,S=G.S); no = n; end; nothing; end
"nodes (variable t): 0, 1, x, y, l_1..l_3 | 20', 19', 17', 18', 16'"
nodp(y) = vcat(nodu(y),1 .- y[[15,17,18,19,21]])
"starts (21 numbers) for a node zero u: all real 20', random points on the curves for 19' and 16'"
function starts22(u, rng; n19=3, n16=2, lim=2.)
    out = Vector{Float64}[]; V2 = V2s(res22(u;full=true)); X6 = XV3(V2); rx() = .5+.6randn(rng)
    for (k,x,f) in reals2(V2)[1]
        (abs(x-.5)<lim && abs(k)<lim) || continue; V3 = orth(hcat(V2,f)); X7 = orth(hcat(X6,up1(f)))
        for _ in 1:n19; x19 = rx(); for (k19,g) in curvek(V3,X7,x19); abs(k19)<lim || continue; V4 = orth(hcat(V3,g)); al = alpha(V4)[1]; E = eigen(al); o = [i for i in 1:4 if isr(E.values[i]) && abs(E.values[i])>1e-6 && abs(real(E.values[i])-.5)<lim]; length(o)<2 && continue
            for a in 1:length(o), b in 1:a-1; U = orth(U2of(V4,real(E.vectors[:,o[a]]),real(E.vectors[:,o[b]]))); X = XV3(U); for _ in 1:n16; x16 = rx(); for (k16,h) in curvek(U,X,x16); abs(k16)<lim && push!(out,[u;k;x;k19;x19;real(E.values[o[a]]);real(E.values[o[b]]);k16;x16]); end; end; end; end; end
    end
    out
end
"14', 15': U = V(7) after 13', nodes (variable t)"
function n1415(P); K = critV(P.V38); t = (K.m[1,1]+K.m[2,2])/2; d = t^2-(K.m[1,1]*K.m[2,2]-K.m[1,2]*K.m[2,1]); (K=K, disc=d, x=d>0 ? [1-t-sqrt(d),1-t+sqrt(d)] : [NaN,NaN], res=norm(K.res)); end
