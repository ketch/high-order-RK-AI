# Newton's method for the tree equations with a preconditioner that makes the 5 + 1 sums orthonormal (recomputed at every step)
@isdefined(live) || include("fullE.jl")
"live vectors b, c, t, y, w (after scaling)"
function vecs(Q); w = wlive(Q); [Q.b1;Q.eta], [Q.cl;Q.y], [Q.t;Q.tr./Q.eta], [Q.yy;Q.yr./Q.eta], [w[1];w[2]./Q.eta]; end
function raw7(z; Q=live(z)); b,c,t,y,w = vecs(Q); [[sum(b.*t.*x) for x in (t, c.*t, c.^2 .*t, y, c.*y, w)]; sum(b.*y.^2)]; end
"matrix P (7 x 7): P raw7 = whitened sums; sum b t x for x orthonormal with weight |b t|, and sum b y'^2 / sum |b| y'^2, y' = y - al t - be ct"
function precond(Q)
    b,c,t,y,w = vecs(Q); X = hcat(t, c.*t, c.^2 .*t, y, c.*y, w); s = sqrt.(abs.(b.*t)); Y = s.*X; nr = [norm(Y[:,k]) for k in 1:6]; F = svd(Y./nr'); k = count(F.S.>1e-9*F.S[1]); P = zeros(7,7); P[1:k,1:6] = (F.Vt[1:k,:]./F.S[1:k])./nr'/norm(s)
    a = (sqrt.(abs.(b)).*X[:,1:2])\(sqrt.(abs.(b)).*y); yy = y-X[:,1:2]*a; n = sum(abs.(b).*yy.^2); P[7,:] = [a[1]^2, 2a[1]*a[2], a[2]^2, -2a[1], -2a[2], 0, 1]/n; P
end
wnorm(z; Q=live(z)) = norm(precond(Q)*raw7(z;Q=Q))
function newtE(z; maxit=60, good=z->true, smax0=.15, tol=1e-11)
    la = 1e-3; smax = smax0; Q = live(z); P = precond(Q); v = P*raw7(z;Q=Q); D = zeros(0,0)
    for it in 1:maxit
        norm(v)<tol && return z,norm(v),it,D
        N = tang(fl,z,RK); D = P*ForwardDiff.jacobian(raw7,z)*N; all(isfinite,D) || return z,norm(v),it,D; S = svd(D); st = false
        for tr in 1:14
            d = -N*(S.V*((S.S./(S.S.^2 .+(la*S.S[1])^2)).*(S.U'*v))); nd = norm(d); nd>smax && (d *= smax/nd); z2,ok = proj(fl,z+d,RK)
            if ok && good(z2); v2 = P*raw7(z2); if all(isfinite,v2) && norm(v2)<norm(v)*(1-1e-3); z = z2; la = max(la/6,1e-14); st = true; break; end; end
            la *= 4; smax = max(smax/2,1e-6)
        end
        st || return z,norm(v),it,D
        smax = min(4smax,smax0); Q = live(z); P = precond(Q); v = P*raw7(z;Q=Q)
    end
    z,norm(v),maxit,D
end
