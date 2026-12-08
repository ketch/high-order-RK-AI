# Levenberg-Marquardt in scaled variables, then least-norm Newton steps
const ERRS = Union{SingularException, DomainError, LAPACKException}
safe(f, v) = try q = f(v); all(isfinite, q) ? q : nothing catch e; e isa ERRS ? nothing : rethrow() end
function lm(f, v; it=200, tol=1e-12, wmin=.1, la=1e-2)
    r = safe(f, v); r === nothing && return v, Inf; n = norm(r); slow = 0
    for k in 1:it
        M = ForwardDiff.jacobian(f, v); all(isfinite, M) || return v, Inf; w = max.(wmin, abs.(v)); F = svd(M*Diagonal(w)); ur = F.U'*r; done = false
        for q in 1:12
            d = -w.*(F.V*(F.S.*ur./(F.S.^2 .+ la*n))); m = maximum(abs.(d./w)); m > .5 && (d *= .5/m); s = safe(f, v+d); nn = s === nothing ? Inf : norm(s)
            if nn < n; slow = nn > .97n ? slow+1 : 0; v = v+d; r = s; n = nn; la = max(la/5, 1e-14); done = true; break; end
            la = max(la*6, 1e-10)
        end
        (!done || slow > 15) && break
        n < tol && break
    end
    v, n
end
"least-norm Newton steps on f = 0"
function polish(f, v; it=8)
    for k in 1:it; r = f(v); M = ForwardDiff.jacobian(f, v); w = max.(.1, abs.(v)); d = -w.*(svd(M*Diagonal(w))\r); v = v+d; norm(d./w) < 1e-13 && break; end
    v
end
