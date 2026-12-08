# Newton's method and descent inside the zero set of F (rank rk), with projection after each step
function proj(F, z, rk; it=10, smax=.3, tol=1e-11)
    n0 = Inf
    for _ in 1:it
        r = F(z); n = norm(r); n<tol && return z,true; (isfinite(n) && n<2 && n<3n0) || return z,false; n0 = n; J = ForwardDiff.jacobian(F,z); all(isfinite,J) || return z,false; S = svd(J); d = S.V[:,1:rk]*((S.U[:,1:rk]'*r)./S.S[1:rk]); norm(d)>smax && return z,false; z -= d
    end
    z, norm(F(z))<1e-9
end
tang(F, z, rk) = svd(ForwardDiff.jacobian(F,z);full=true).V[:,rk+1:end]
"minimize |g| inside {F = 0}; good(z): admissible"
function descend(F, g, z, rk; maxit=80, smax=.15, tol=1e-11, good=z->true, stall=1e-4)
    v = g(z); la = 1e-3
    for it in 1:maxit
        norm(v)<tol && return z,norm(v),it
        N = tang(F,z,rk); D = ForwardDiff.jacobian(g,z); all(isfinite,D) || return z,norm(v),it; S = svd(D*N); st = false
        for _ in 1:14
            d = -N*(S.V*((S.S./(S.S.^2 .+(la*S.S[1])^2)).*(S.U'*v))); nd = norm(d); nd>smax && (d *= smax/nd); z2,ok = proj(F,z+d,rk)
            if ok; v2 = g(z2); if all(isfinite,v2) && norm(v2)<norm(v)*(1-stall) && good(z2); z = z2; v = v2; la = max(la/5,1e-12); st = true; break; end; end
            la *= 5; smax2 = nd; nd<1e-7 && break; la>1 && (smax /= 3)
        end
        st || return z,norm(v),it
        smax = min(smax*1.5,.15)
    end
    z,norm(v),maxit
end
trycatch(f) = try; f(); catch e; (e isa SingularException || e isa LinearAlgebra.LAPACKException || e isa ArgumentError || e isa DomainError) || rethrow(); nothing; end
