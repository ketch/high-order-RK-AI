# nod46.jl: order 20 with 46 stages, condition B(J^3 om, .) in <nu22, nu23, nu24> after elimination of y4, y3 (NOTES.md, Section 7).
# v = k x3 x4 x5 d y5 c D (8); seven equations: quartic for y5; nu22(K) = 0; xi, xi t, theta of rank 2 on La (2); theta(q) theta(t^2 q) = theta(tq)^2; two linear relations.  xi = B(J^3 om, .), theta = xi J, La = <q, tq, t^2 q, T'>
isdefined(Main, :sys46) || include("live46.jl")
function nod(v::Vector{T}, i12) where T
    k, x3, x4, x5, d, y5, c, D = v; C, Ci, KK = TC(T); co(f) = (g = pad(f, 11); T[sum(C[i,j]*g[j+1] for j in i:10) for i in 1:10]); L = leftS(k, i12[1], i12[2], x3, x4, x5); L === nothing && return nothing; R = quart5(L.x, L.s); e1 = ev(R.q, y5)/sum(abs.(R.q).*T[abs(val(y5))^i for i in 0:length(R.q)-1])
    g = [Jp(R.Ti), Jp(R.p), Jp(tm(R.p)), Jp(tmk(R.p, 2)), Jp(tmk(R.p, 3))]; rho = solv(T[ev(f, a) for f in g, a in L.x], reshape(T[-ev(f, y5) for f in g], 5, 1))[:,1]; n22 = nrd(T[sum(Ci[j,i]*((d*y5)^j+sum(rho[a]*(d*L.x[a])^j for a in 1:5)) for j in 1:i) for i in 1:10]); nK = co(KK); e2 = dtp(n22, nK)
    B, s6 = La5(L.x, L.s, y5, R); q0 = scl(B[2], d); Tp = scl(B[1], d); F4 = [q0, pad(tm(q0), 11), pad(tmk(q0, 2), 11), Tp]; La = gs([pad(f, 11) for f in F4]); v0, om = vom(D); J3 = Jp(Jp(Jp(om))); sc1(f) = T[f[i]/c^(i-1) for i in eachindex(f)]; wf = gs([pad(sc1(f), 13) for f in (Jp(J3), J3, tm(J3))]); pr(w) = T[BB(w, f, one(T)) for f in La]
    t0, x0, xt = pr.(wf); Z = compl(onb([t0, x0]), 4); eab = T[dtp(xt, z) for z in Z]/sqrt(dtp(xt, xt)); th(f) = BB(wf[1], f, one(T)); a, b, g2, g3 = [th(f) for f in F4]; ec = (a*g2-b^2)/(abs(val(a*g2))+val(b)^2); y4 = b/a
    U = [F4; [pad(tmk(q0, 3), 11), pad(tm(Tp), 11)]; [pad(Jp(f), 11) for f in F4]; [pad(KK, 11)]]; nU = [l2(f) for f in U]; W9 = compl([n22], 10); CU = [co(f)/n for (f, n) in zip(U, nU)]; rows = [T[dtp(w, c) for c in CU] for w in W9]; zz = compl(onb(rows), 11); vals = T[a, b, g2, g3, y4*g2, y4*g3, 0, 0, 0, 0, 0]./nU; er = T[dtp(z, vals) for z in zz]/sqrt(dtp(vals, vals))
    # y3 from (xi t - y3 xi) parallel to theta on La
    xf(h) = T[BB(pad(sc1(h), 13), f, one(T)) for f in La]; X0, X1, TH = xf(J3), xf(J3)-c*xf(tm(J3)), xf(Jp(J3)); p0, p1 = prj(X0, [nrd(TH)]), prj(X1, [nrd(TH)]); (; eq=T[[e1, e2]; eab; [ec]; er], y4, y3=dtp(p1, p0)/dtp(p0, p0), L, s6)
end
function newtn(F, u, m; it=60, tol=1e-9, mx=0.15, cut=1e-3)          # as newtp, for any function F(u).eq
    f(v) = (PM_[] == 1 && empty!(PIV); PC[] = 0; s = F(v); s === nothing ? fill(eltype(v)(NaN), m) : s.eq[1:m]); l = 1.0; n = Inf; try; for k in 1:it
        PM_[] = 1; M = ForwardDiff.jacobian(f, u, ForwardDiff.JacobianConfig(f, u, ForwardDiff.Chunk{length(u)}())); PM_[] = 2; r = f(u); (all(isfinite, M) && all(isfinite, r)) || return u, Inf, k; S = svd(M); p(r) = -(S.V*((S.U'*r)./S.S)); d = p(r); n = norm(d); n < tol && return u+d, n, k; l = min(1.0, 4l, mx/n); ok = false
        while l > cut*min(1, mx/n); y = u+l*d; g = try f(y) catch e; e isa EX ? nothing : rethrow() end; if g !== nothing && all(isfinite, g) && norm(p(g)) < (1-l/4)*n; u = y; ok = true; break; end; l /= 2; end; ok || return u, n, k; end; finally; PM_[] = 0; end; u, n, it
end
