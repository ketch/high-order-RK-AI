"""Newton path: damped Newton iteration with least-norm steps; the damping factor is controlled by the deviation from the ray r = (1-lambda) r0, measured as a Newton step (affine invariant). For systems without poles whose equations are independent (redw.jl).
Returns point, residual, steps, reason (:ok, :steps, :small, :large, :jac)"""
function nflow(f, g, v; nst=400, lmin=1e-5, smax=.5, vmax=15.0, tgt=.15, tol=1e-9, renorm=identity)
    r = safe(g, v); r === nothing && return v, Inf, 0, :start; la = .1; k = 0
    while k < nst
        k += 1; v = renorm(v); M = try jaco(f, v) catch e; e isa ERRS ? nothing : rethrow() end; (M === nothing || !all(isfinite, M)) && return v, norm(r), k, :jac; w = max.(.2, abs.(v)); F = svd(M*Diagonal(w)); F.S[end] < 1e-13*F.S[1] && return v, norm(r), k, :sing; pin(q) = F.V*((F.U'*q) ./ F.S); s = -pin(r); ns = norm(s)
        while true
            lam = min(la, 1.0, smax/maximum(abs, s)); z = v .+ (lam .* w) .* s; q = safe(g, z); e = q === nothing ? Inf : norm(pin(q .- (1-lam) .* r))/(lam*ns)
            if e < .5; v = z; r = q; la = min(1.0, lam*clamp(tgt/(e+1e-9), .4, 3.0)); break; end
            la = lam*clamp(tgt/e, .05, .5); la < lmin && return v, norm(r), k, :small
        end
        n = norm(r); n < tol && return v, n, k, :ok; maximum(abs, v) > vmax && return v, n, k, :large
    end
    v, norm(r), k, :steps
end
"homogeneous groups with norm 1 (the equations do not depend on the norms); nodes unchanged"
function hnorm(q, v); v = copy(v); i = 1+q.p.I; for k in q.hom; v[i+1:i+k] = v[i+1:i+k] ./ norm(v[i+1:i+k]); i += k; end; v; end
