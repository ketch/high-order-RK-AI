# leftA.jl: left end of type T' over the opening II alpha F4 (type A), 18 stages, unit d = 1; NOTES.md, Section 3
evp(f, x) = evalpoly(x, f)
const CASES = ((0.15180795747, 1.579613, 0.4609566, 0.4734258), (0.15180795747, 1.579613, 0.7846382, 0.4734258), (0.157054521785, 1.089182, 0.4447237, 0.5227027), (0.157054521785, 1.089182, 1.795724, 0.5227027))
function v0h(k::T) where T
    p3 = pmul(T[0,1], pmul(T[-1,1], T[-one(T)/2,1])); u4 = sh(p3, k); h = Jp(u4); e = (72k^3-108k^2+12k+12)/(6k^4-10k^3+3k^2); T[0; 1; [e*h[j+1]/(j-1) for j in 2:5]], h, u4
end
function leftdata(cs)
    k0, x10, x20, x80 = BigFloat.(CASES[cs]); z = BigFloat[k0, x10]; g(z) = (H = Jp(Jp(v0h(z[1])[1])); typeof(z[1])[evp(H, z[2]), evp(Jp(H), z[2])])
    for _ in 1:60; M = ForwardDiff.jacobian(g, z); d = M\g(z); z -= d; norm(d) < big(10.0)^(-DIG-95) && break; end; k, x1 = z; v0, h, u4 = v0h(k); G3 = Jp(Jp(Jp(v0))); x2 = nwt(x->evp(G3, x), x20); x8 = nwt(x->evp(v0, x)*evp(h, one(x))-evp(h, x)*evp(v0, one(x)), x80); println("left: k, x1 residual ", Float64(maximum(abs.(g(z))))); (; k, x1, x2, x8, v0, h, u4)
end
"functional on 1, t, .., t^TOPK with given values on polynomials of V_n (n conditions)"
function funv(ps, vals::Vector{T}, n) where T; M = T[(j+1 <= length(p) ? p[j+1] : zero(T)) for p in ps, j in 1:n]; s = gsolve(M, reshape(vals, :, 1)); T[0; s[:,1]; zeros(T, TOPK-n)]; end
function leftA(L, x3d, x4d, d)
    T = BigFloat; k, x1, x2, x8, v0, h, u4 = L.k, L.x1, L.x2, L.x8, L.v0, L.h, L.u4; o = one(T); zz = zero(T); x3, x4 = x3d/d, x4d/d; apn(nu, f) = sum(nu[i]*f[i] for i in eachindex(f)); al2 = o/3; a = k^3*(6k^2-15k+10); w = sh(u4, x8); om = Jp(v0)
    H = Half{T}(T[zz,al2,o/2,o,o], [99,4,3], [T[o,zz,zz,zz,zz], T[zz,zz,zz,zz,o], T[o/6,zz,2o/3,o/6,zz]], [T[q == 0 ? o : zz for q in 0:TOPK], Ev(o), Iv(o)], [T[], T[al2], T[o/2-o/(8al2), o/(8al2)], T[o+o/(2al2)-2, -o/(2al2), 2], T[o/6,zz,2o/3,o/6]], 0.0)
    ad(a...) = (H.res = 0.; add!(H, a..., true); println("  left stage ", length(H.c), " node ", Float64(H.c[end]), " consistency ", H.res, " equal nodes ", JORD[]))
    ad(4, k, Dv(o,1)+(1-k)/k*D0(T,1)); ad(5, k, Ev(k)-a*Ev(o)); ad(5, x8, Ev(x8)-evp(h,x8)/evp(h,o)*Ev(o))
    n9 = funv([h, tm(h), v0, tm(v0), om, w], T[0,0,0,0,0,1], 6); x9 = apn(n9, tm(w)); ad(6, x9, n9); x10 = T(17)/20
    g10 = sh(h, x10); n10 = funv([v0, tm(v0), om, g10, w, h], T[0,0,0,0,0,1], 6); ad(6, x10, n10); Q = [v0, tm(v0), tm(tm(v0)), om, tm(om), Jp(om)]; n11 = funv([Q; [T[0,0,0,0,0,0,0,1]]], T[0,0,0,0,0,0,1], 7); x11 = apn(n11, tm(g10))/apn(n11, g10); ad(7, x11, n11)
    # x12, x13: y = t^2 v0 - s t v0 + p v0, (Jy)(x1) = 0 and x3 (linear equations for s, p, al, be, ta): w1 = y-(al+be t)om, f = w1-ta Jom;  f(x1) = f(x2) = 0, (Jf)(x1) = (Jf)(x2) = (Jf)(x3) = 0
    Ho = Jp(om); bs = [tm(v0), v0, om, tm(om), Ho]; y2 = tm(tm(v0)); M = T[[evp(g, x1) for g in bs]'; [evp(g, x2) for g in bs]'; [evp(Jp(g), x1) for g in bs]'; [evp(Jp(g), x2) for g in bs]'; [evp(Jp(g), x3) for g in bs]']; r = -T[evp(y2,x1), evp(y2,x2), evp(Jp(y2),x1), evp(Jp(y2),x2), evp(Jp(y2),x3)]; s = M\r
    di = s[1]^2-4s[2]; di > 0 || error("x12, x13 not real"); x12, x13 = (-s[1]+sqrt(di))/2, (-s[1]-sqrt(di))/2; println("  x12, x13 ", Float64.((x12, x13)))
    fq(v) = funv([Q; [T[0,0,0,0,0,0,0,1]]], T[v; 0], 7); for x in (x12, x13); ad(7, x, fq(T[1,x,x^2,0,0,0])); end
    # 14: values on Q: v0, t v0 -> 0, t^2 v0 -> g, om -> 1, t om -> x14, Jom -> 0;  f = y+s3 om+s4 t om + s5 Jom in the kernel: g+s3+s4 x14 = 0
    x14 = T(-3)/10; g = -(s[3]+s[4]*x14); ad(7, x14, fq(T[0,0,g,1,x14,0])); for x in (x1, x2, x3, x4); ad(8, x, Ev(x)); end
    n = length(H.c); A = zeros(T, n, n); for i in 1:n, j in 1:i-1; A[i,j] = d*H.A[i][j]; end; println("  rows of the live stages on 2..14: ", Float64(maximum(abs(H.rows[end-q][i]) for q in 0:3, i in 2:14))); A, d*H.c
end
