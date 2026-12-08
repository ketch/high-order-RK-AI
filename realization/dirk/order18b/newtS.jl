# Newton's method for the four tree equations inside the zero set of fl, preconditioned (as ../order17/newtE.jl)
@isdefined(live) || include("fullS.jl")
function newtS(z; maxit=60, good=z->true, smax0=.15, tol=1e-11)
    la = 1e-3; smax = smax0; Q = live(z); P = precond(Q); v = P*raw4(z;Q=Q); D = zeros(0,0)
    for it in 1:maxit
        norm(v)<tol && return z,norm(v),it,D
        N = tang(fl,z,RK); D = P*ForwardDiff.jacobian(raw4,z)*N; all(isfinite,D) || return z,norm(v),it,D; S = svd(D); st = false
        for tr in 1:14
            d = -N*(S.V*((S.S./(S.S.^2 .+(la*S.S[1])^2)).*(S.U'*v))); nd = norm(d); nd>smax && (d *= smax/nd); z2,ok = proj(fl,z+d,RK)
            if ok && good(z2); v2 = P*raw4(z2); if all(isfinite,v2) && norm(v2)<norm(v)*(1-1e-3); z = z2; la = max(la/6,1e-14); st = true; break; end; end
            la *= 4; smax = max(smax/2,1e-6)
        end
        st || return z,norm(v),it,D
        smax = min(4smax,smax0); Q = live(z); P = precond(Q); v = P*raw4(z;Q=Q)
    end
    z,norm(v),maxit,D
end
