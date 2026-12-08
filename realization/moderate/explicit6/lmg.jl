# From sp11.jl: functionals of the chain (psis) and the least-squares iteration (lmg)
"functionals f -> integral over [0,h] of w(y) (y-x_(k+1))..(y-x_I) f(y) dy on P_j, k = 0..I; the basis is evaluated once"
function psis(c::Ctx{T}, h::S, w, x, j) where {T,S}
    I = length(x); n = length(c.gx); R = [zeros(S, c.N+1) for _ in 0:I]
    for q in 1:n; y = c.gx[q]*h; b = basis(y, c.N, T); z = c.gw[q]*h*w(y); for k in I:-1:0; r = R[k+1]; @inbounds for a in 1:j+1; r[a] += z*b[a]; end; k > 0 && (z *= y-x[k]); end; end
    R
end
"Levenberg-Marquardt in the scaled variables v ./ w with geodesic acceleration (second directional derivative by a difference quotient); dependent equations do no harm"
function lmg(f, v; it=200, tol=1e-12, wmin=.2, la=1e-2, pat=12, geo=true, fac=.95)
    r = safe(f, v); r === nothing && return v, Inf; n = norm(r); slow = 0; n < tol && return v, n
    for k in 1:it
        M = try ForwardDiff.jacobian(f, v) catch e; e isa ERRS ? nothing : rethrow() end; (M === nothing || !all(isfinite, M)) && return v, n; w = max.(wmin, abs.(v)); A = M*Diagonal(w); F = svd(A); ur = F.U'*r; done = false
        for q in 1:12
            D = F.S ./ (F.S.^2 .+ la*n); s = -(F.V*(D .* ur)); m = maximum(abs, s); m > .5 && (s *= .5/m)
            if geo
                h = .1; t = safe(f, v .+ h .* w .* s); t === nothing && (la = max(la*6, 1e-10); continue); acc = (2/h) .* ((t .- r) ./ h .- A*s); a = -.5 .* (F.V*(D .* (F.U'*acc))); if 2norm(a) > .75norm(s); la = max(la*4, 1e-10); q < 12 && continue; else; s = s .+ a; end
            end
            t = safe(f, v .+ w .* s); nn = t === nothing ? Inf : norm(t)
            if nn < n; slow = nn > fac*n ? slow+1 : 0; v = v .+ w .* s; r = t; n = nn; la = max(la/5, 1e-14); done = true; break; end
            la = max(la*6, 1e-10)
        end
        (!done || slow > pat || maximum(abs, v) > 60 || n < tol) && break
    end
    v, n
end
