# halfS.jl: rows of A of the left end S'' (leftS.jl) by Lemma A, 21 stages; needs blib.jl, leftA.jl (funv), leftS.jl
function halfS(L, d, w1, w2; quiet=false)
    T = BigFloat; k, v0, h, u4, om = L.k, L.v0, L.h, L.u4, L.om; o = one(T); zz = zero(T); apn(nu, f) = sum(nu[i]*f[i] for i in 1:min(length(f), length(nu))); al2 = o/3; a = k^3*(6k^2-15k+10); x8 = L.x8; w = sh(u4, x8)
    H = Half{T}(T[zz,al2,o/2,o,o], [99,4,3], [T[o,zz,zz,zz,zz], T[zz,zz,zz,zz,o], T[o/6,zz,2o/3,o/6,zz]], [T[q == 0 ? o : zz for q in 0:TOPK], Ev(o), Iv(o)], [T[], T[al2], T[o/2-o/(8al2), o/(8al2)], T[o+o/(2al2)-2, -o/(2al2), 2], T[o/6,zz,2o/3,o/6]], 0.0); mr = 0.0
    ad(a...) = (H.res = 0.; add!(H, a..., true); mr = max(mr, H.res); quiet || println("  left stage ", length(H.c), " node ", round(Float64(d*H.c[end]), digits=6), " consistency ", H.res, " equal nodes ", JORD[]))
    ad(4, k, Dv(o,1)+(1-k)/k*D0(T,1)); ad(5, k, Ev(k)-a*Ev(o)); ad(5, x8, Ev(x8)-evp(h,x8)/evp(h,o)*Ev(o)); n9 = funv([h, tm(h), v0, tm(v0), om, w], T[0,0,0,0,0,1], 6); ad(6, apn(n9, tm(w)), n9); x10 = T(17)/20
    g10 = sh(h, x10); n10 = funv([v0, tm(v0), om, g10, w, h], T[0,0,0,0,0,1], 6); ad(6, x10, n10); Q = [v0, tm(v0), tmk(v0,2), om, tm(om), Jp(om)]; t7 = T[0,0,0,0,0,0,0,1]; n11 = funv([Q; [t7]], T[0,0,0,0,0,0,1], 7); ad(7, apn(n11, tm(g10))/apn(n11, g10), n11)
    fq(v) = funv([Q; [t7]], T[v; 0], 7); for x in (w1, w2); ad(7, x, fq(T[1,x,x^2,0,0,0])); end; J1 = Jp(om); E8 = [om, tm(om), tmk(om,2), J1, tm(J1), Jp(J1), L.f4[1:9], abs(L.rho[2]) > abs(L.rho[1]) ? v0 : tm(v0)]
    f8(v) = funv(E8, T.(v), 8); n14 = f8([0,0,0,0,0,0,0,1]); y = pmul(T[w1*w2, -w1-w2, 1], v0); p0 = apn(n14, tm(y))/apn(n14, y); ad(8, p0, n14); for s in (1, -1); a = (-L.e1+s*sqrt(L.di))/2; ad(8, a, f8([1,a,a^2,0,0,0,0,0])); end
    ad(8, L.x[1], Ev(L.x[1])); for j in 2:5; ad(9, L.x[j], Ev(L.x[j])-L.s[j]*Ev(L.x[1])); end; n = length(H.c); A = zeros(T, n, n); for i in 1:n, j in 1:i-1; A[i,j] = d*H.A[i][j]; end; println("  left end: consistency ", mr, ", rows of 17..21 on 2..16: ", Float64(maximum(abs(H.rows[end-q][i]) for q in 0:4, i in 2:16)), ", p0 ", Float64(d*p0)); A, d*H.c
end
