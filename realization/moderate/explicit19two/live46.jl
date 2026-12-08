# live46.jl: live system of order 20 with 46 stages after elimination, NOTES.md, Section 7.  Unknowns u = k x3 x4 x5 d y5 y4 y3 ka c D (x_i, y5 in the unit d); eleven equations (three for the left end and the middle nodes, eight for the right end; branch in which 17' annihilates J om, so that the nodes of 15', 16' are hidden).
isdefined(Main, :corea) || include("find43b.jl")
const G10 = [1/big(i+j+1) for i in 1:10, j in 1:10]; const C10b = Matrix(cholesky(Symmetric(G10)).U); const C10 = Float64.(C10b); const C10i = Float64.(inv(C10b))             # coordinates in an orthonormal basis of V_10
const KKb = let M = [big(1)*factorial(big(a))*factorial(big(j))/factorial(big(a+j+1)) for a in 1:9, j in 1:10]; v = [M[:,1:9]\(-M[:,10]); big(1)]; [big(0); v/sqrt(v'*G10*v)]; end                     # K in V_10 with B(V_9, K) = 0
TC(::Type{T}) where T = bt2(T) === BigFloat ? (C10b, inv(C10b), KKb) : (C10, C10i, Float64.(KKb)); bt2(::Type{T}) where T = T; bt2(::Type{ForwardDiff.Dual{G,V,M}}) where {G,V,M} = bt2(V)
dtp(a, b) = sum(a[i]*b[i] for i in eachindex(a)); nrd(v) = v/sqrt(dtp(v, v)); prj(v, O) = (for _ in 1:2, q in O; v = v-dtp(q, v)*q; end; v)
onb(V::Vector{Vector{T}}, O=Vector{T}[]) where T = (Q = copy(O); for v in V; push!(Q, nrd(prj(nrd(v), Q))); end; Q)
"orthonormal basis of the complement of O in R^n (unit vectors, pivoted by value; PM_[] = 1: pivots are recorded, 2: the recorded pivots are used again, so that bases and signs are continuous)"
const PIV = Int[]; const PM_ = Ref(0); const PC = Ref(0)
pick(v) = (PM_[] == 2 ? (PC[] += 1; PIV[PC[]]) : (k = argmax(v); PM_[] == 1 && push!(PIV, k); k))
function compl(O::Vector{Vector{T}}, n) where T; Q = copy(O); E = [T[i == k for i in 1:n] for k in 1:n]; m = n-length(O); for _ in 1:m; P = [prj(e, Q) for e in E]; k = pick([dtp(val.(p), val.(p)) for p in P]); push!(Q, nrd(P[k])); end; Q[end-m+1:end]; end
"s-side: orthonormal basis of V_8 in s"
gb8(::Type{T}) where T = (Ci = TC(T)[2]; [T[0; Ci[1:8,j]] for j in 1:8])
function sys46(u::Vector{T}, i12) where T
    k, x3, x4, x5, d, y5, y4, y3, ka, c, D = u; C, Ci, KK = TC(T); co(f) = (g = pad(f, 11); T[sum(C[i,j]*g[j+1] for j in i:10) for i in 1:10]); L = leftS(k, i12[1], i12[2], x3, x4, x5); L === nothing && return nothing; R = quart5(L.x, L.s); pw(y, n) = T[abs(val(y))^i for i in 0:n]
    e1 = ev(R.q, y5)/sum(abs.(R.q).*pw(y5, length(R.q)-1)); g = [Jp(R.Ti), Jp(R.p), Jp(tm(R.p)), Jp(tmk(R.p, 2)), Jp(tmk(R.p, 3))]; rho = solv(T[ev(f, a) for f in g, a in L.x], reshape(T[-ev(f, y5) for f in g], 5, 1))[:,1]
    n22 = nrd(T[sum(Ci[j,i]*((d*y5)^j+sum(rho[a]*(d*L.x[a])^j for a in 1:5)) for j in 1:i) for i in 1:10]); nK = co(KK); e2 = dtp(n22, nK); B, s6 = La5(L.x, L.s, y5, R); La = gs([scl(f, d) for f in B]); comb(v, F) = lc(v, F)
    nul(V, O) = (Q = onb(V, O); compl(Q, 10)[1]); sub(F, n) = (a = T[dtp(n, co(f)) for f in F]; ([lc(z, F) for z in compl([nrd(a)], length(F))], lc(nrd(a), F))); n23 = nul([co(h) for f in La for h in (Jp(f), tm(f)-y4*pad(f, length(f)+1))], [n22]); e3 = dtp(n23, nK)
    L3, _ = sub(La, n23); n24 = nul([[nK]; [co(h) for f in L3 for h in (Jp(f), tm(f)-y3*pad(f, length(f)+1))]], [n22, n23]); L2, l3 = sub(L3, n24); W6 = compl(onb([n22, n23, n24, nK]), 10); G8 = gb8(T); poly(w) = T[0; [sum(Ci[j,i]*w[i] for i in j:10) for j in 1:10]]
    rows = [T[BB(b, Jp(poly(w)), one(T)) for b in G8] for w in W6]; h = T[0,0,0,0,0,0,cos(ka),sin(ka)]; gv = compl(onb([rows; [h]]), 8)[1]; gp = lc(gv, G8); fg(f) = BB(gp, f, one(T))
    S4 = [pad(f, 12) for f in (L2[1], L2[2], tm(L2[1]), tm(L2[2]))]; mt = [lc(z, S4) for z in compl(onb([T[fg(f) for f in S4], T[fg(tm(f)) for f in S4]]), 4)]; m4 = [pad(f, 12) for f in (Jp(L2[1]), Jp(L2[2]), mt[1], mt[2])]; m4 = gs(m4)
    v0, om = vom(D); om = om/l2(T[om[i]/c^(i-1) for i in eachindex(om)]); sc1(f) = T[f[i]/c^(i-1) for i in eachindex(f)]; J1 = Jp(om); J2 = Jp(J1); J3 = Jp(J2); pr(w) = T[BB(w, f, one(T)) for f in m4]; nf(f) = (g = pad(sc1(f), 12); g/l2(g))
    # B(J^3 om, .) in <nu22, nu23, nu24> (6 equations on W6); then J^2 om lies in the pencil of g.  s J^2 om parallel to J^2 om on the two elements mt (1); s^2 J om in <J om, s J om, J^2 om> on M4 (1)
    j3 = nf(J3); xi = nrd(T[BB(j3, poly(T[q == r for r in 1:10]), one(T)) for q in 1:10]); e6 = T[dtp(xi, w) for w in W6]; wo = gs([pad(sc1(f), 12) for f in (J2, tm(J2))]); mg = gs([pad(f, 12) for f in mt]); pa, pb = T[BB(wo[1], f, one(T)) for f in mg], T[BB(wo[2], f, one(T)) for f in mg]; epr = (pa[1]*pb[2]-pa[2]*pb[1])/sqrt(dtp(pa, pa)*dtp(pb, pb))
    wj = gs([pad(sc1(f), 12) for f in (J2, J1, tm(J1), tm(tm(J1)))]); Oj = onb([pr(wj[1]), pr(wj[2]), pr(wj[3])]); m1 = compl(Oj, 4)[1]; a4 = pr(wj[4]); ecc = dtp(a4, m1)/sqrt(dtp(a4, a4)); mu1 = lc(m1, m4)
    ph(f) = BB(om, f, c); P0(f) = ph(Jp(f)); P1(f) = ph(Jp(tm(f))); Pj(f) = ph(Jp(Jp(f))); MM3 = T[P(lc(q, m4)) for P in (P0, P1, Pj), q in Oj]; sl = solv(MM3, T[i == j for i in 1:3, j in 1:3]); bs = [lc(lc(sl[:,q], Oj), m4) for q in 1:3]; Pt(f) = P1(tm(f)); cq = T[-Pt(bs[1]), -Pt(bs[2]), one(T)]; x20 = Pj(tm(bs[3]))          # X^2 = Pt(b1)+Pt(b2) X; nodes (in t) of 18', 19' and of 20'
    qd(F, f0, f1, f2) = (a = [(f0(f), f1(f), f2(f)) for f in F]; (p, q) = a; T[p[2]*q[3]-q[2]*p[3], -(p[1]*q[3]+p[2]*q[2]-q[1]*p[3]-q[2]*p[2]), p[1]*q[2]-q[1]*p[2]])          # quadratic whose roots are the nodes of a pair
    (; eq=T[[e1, e2, e3]; e6; [epr, ecc]], L, rho, s6, La, L3, l3, L2, pen=[lc(w, G8) for w in compl(onb(rows), 8)], penc=compl(onb(rows), 8), gp, cq, x20, mu1, bs, om, qy=qd(L2, fg, f->fg(tm(f)), f->fg(tmk(f, 2))), m4, n22, n23, n24)
end
rq(q) = (D = q[2]^2-4q[1]*q[3]; D > 0 ? [(-q[2]+sqrt(D))/2q[3], (-q[2]-sqrt(D))/2q[3]] : typeof(D)[])
"random start: y5, d, y4 from their own equations"
zero1(f, a, b, n) = (r = Float64[]; x = range(a, b, length=n); v = [f(t) for t in x]; for i in 1:n-1; (isfinite(v[i]) && isfinite(v[i+1]) && v[i]*v[i+1] < 0) || continue; l, h, fl = x[i], x[i+1], v[i]; for _ in 1:40; m = (l+h)/2; fm = f(m); fm*fl > 0 ? (l = m) : (h = m); end; abs(f(l)) < 1e-6*max(abs(v[i]), abs(v[i+1])) && push!(r, (l+h)/2); end; r)
"damped Newton iteration (pseudo-inverse of rank m = number of equations) for the first m equations with recorded pivots; also returns the step sizes"
function newtp(u, i, m; it=40, tol=1e-10, mx=0.15, cut=1e-3)
    f(v) = (PM_[] == 1 && empty!(PIV); PC[] = 0; s = sys46(v, i); s === nothing ? fill(eltype(v)(NaN), m) : s.eq[1:m]); l = 1.0; n = Inf
    try
        for k in 1:it
            PM_[] = 1; M = ForwardDiff.jacobian(f, u, ForwardDiff.JacobianConfig(f, u, ForwardDiff.Chunk{11}())); PM_[] = 2; r = f(u); (all(isfinite, M) && all(isfinite, r)) || return u, Inf, k; S = svd(M); p(r) = -(S.V*((S.U'*r)./S.S)); d = p(r); n = norm(d); n < tol && return u+d, n, k; l = min(1.0, 4l, mx/n); ok = false
            while l*n > 1e-9 && l > cut; y = u+l*d; g = try f(y) catch e; e isa EX ? nothing : rethrow() end; if g !== nothing && all(isfinite, g) && norm(p(g)) < (1-l/4)*n; u = y; ok = true; break; end; l /= 2; end
            ok || return u, n, k
        end
    finally; PM_[] = 0; end
    u, n, it
end
"Newton's method for all eleven equations in BigFloat (least-norm corrections, rows weighted by the inverse of the double-precision factorization); returns (u, last correction)"
function newtbig(u, i; it=12, bits=200, big1=0.3)
    setprecision(BigFloat, bits) do; v = BigFloat.(u); f(w) = (s = sys46(w, i); s === nothing ? fill(eltype(w)(NaN), 11) : s.eq); n = Inf
        for k in 1:it; M = ForwardDiff.jacobian(f, v); r = f(v); all(isfinite, M) || return v, Inf; sc = [sqrt(sum(abs2, M[j,:])) for j in 1:11]; M = M./sc; d = -(M\(r./sc)); n = Float64(norm(d)); n > big1 && (d *= big1/n); v += d; n > 30 && return v, n; n < 1e-35 && return v, n; end; v, n; end
end
