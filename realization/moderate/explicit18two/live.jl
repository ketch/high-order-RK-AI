# live.jl: live system after elimination, general number of left live nodes x_i (4: order 18 with 39 stages; 5: order 19 with 43 stages).  NOTES.md, Section 4.
# phi(f) = int om(1-t) f(t) dt, p = t prod(t-x_i), p1 = p*cubic, p2 = p1/(t-y2), p3 = p2/(t-y3), p4 = p.
# TWO equations for (x, c, D): e5 = phi(J^3 p2) = 0 and C = det of three linear equations for q2 = (1,t,t^2).coefficients = 0.  Then y1 from ONE equation fin(y1) = 0.
isdefined(Main, :pmul) || include("pol.jl")
isdefined(Main, :rroots) || include("elim.jl")
function core(S::Bas{T}, pm) where T
    y2, y3, y4 = S.ys[PERMS[pm]]; om, c = S.om, S.c; phi(f) = BB(om, f, c); p4 = S.p; p3 = sh(p4, y4); p2 = sh(p3, y3); p1 = sh(p2, y2)          # p's not rescaled: (t-y2) p2 = p1 etc.
    J2(f) = Jp(Jp(f)); J3(f) = Jp(J2(f)); t2(f) = tm(tm(f)); P = (p1, p2, p3, p4); e5 = phi(J3(p2))/l2(J3(p2)); m0, m1, m2 = phi(Jp(p1)), phi(Jp(tm(p1))), phi(Jp(t2(p1))); De = m0*m2-m1^2
    al = T[phi(J2(f)) for f in P]; ga = T[phi(J3(f)) for f in P]; b0 = T[phi(Jp(f)) for f in P]; b1 = T[phi(Jp(tm(f))) for f in P]; d0 = al; d1 = T[phi(Jp(tm(Jp(f)))) for f in P]; a32 = ga[3]/al[2]
    Yl(u, v) = (T(u*m2-v*m1), T(-u*m1+v*m0)); k21 = Yl(d0[2], d1[2]); k31 = Yl(d0[3]-a32*b0[2], d1[3]-a32*b1[2]); w(f) = T[phi(f), phi(tm(f)), phi(t2(f))]; w1, w1t = w(p1), w(tm(p1))
    R1 = w(Jp(p1)); R3 = De*w(Jp(p2))-k21[1]*w1-k21[2]*w1t; R4 = De*(w(Jp(p3))-a32*w(p2))-k31[1]*w1-k31[2]*w1t; M = T[nrm(R1)'; nrm(R3)'; nrm(R4)']; Cd = dt(M)
    (; e5, Cd, M, m=(m0,m1,m2), De, al, ga, b0, b1, d0, d1, a32, k21, k31, P, w1, w1t, y2, y3, y4)
end
"everything else for given y1"
function fin(S::Bas{T}, K, y1::T) where T
    o = one(T); c = S.c; phi(f) = BB(S.om, f, c); m0, m1, m2 = K.m; q2 = kerv(K.M[1:2,:]); u = kerv(K.M[[1,3],:]); sum(abs2, val.(u)) > sum(abs2, val.(q2)) && (q2 = u); u = kerv(K.M[[2,3],:]); sum(abs2, val.(u)) > sum(abs2, val.(q2)) && (q2 = u); q2 = q2/q2[3]
    k = (y1*sum(q2.*K.w1)-sum(q2.*K.w1t))/(m1-y1*m0); r3(f) = phi(q2[1]*pad(f, length(f)+2)+q2[2]*pad(tm(f), length(f)+2)+tm(tm(f)))+k*phi(Jp(f)); p1, p2, p3, p4 = K.P; Xp = (m2-y1*m1)/(m1-y1*m0); Y(u, v) = (u*(m2-y1*m1)-v*(m1-y1*m0))/K.De
    a21 = (K.k21[1]+y1*K.k21[2])/K.De; a31 = (K.k31[1]+y1*K.k31[2])/K.De; a32 = K.a32; a42(q) = (K.ga[4]-q*K.al[3])/K.al[2]; a41(q) = (a = a42(q); Y(K.d0[4]-a*K.b0[2]-q*K.b0[3], K.d1[4]-a*K.b1[2]-q*K.b1[3])); s3 = r3.(K.P); g(q) = r3(Jp(p4))-q*s3[3]-a42(q)*s3[2]-a41(q)*s3[1]; g0, g1 = g(zero(T)), g(o); q = g0/(g0-g1)
    N = 14; pd(f) = pad(f, N); V = [pd(sh(p1, y1)), pd(Jp(p1)), pd(Jp(p2))-a21*pd(p1), pd(Jp(p3))-a31*pd(p1)-a32*pd(p2), pd(Jp(p4))-a41(q)*pd(p1)-a42(q)*pd(p2)-q*pd(p3)]; V = gs(V)
    Q = T[BB(b, f, o) for f in V, b in S.B6[[1,2,3,5,6]]]; F = dt(Q); e1c = -c*(2+q2[2]+0)      # placeholder, see anod
    # q2 in t -> quadratic in z: t = 1-cz ; roots t_a = nodes of 15', 16'
    di = q2[2]^2-4q2[1]; ta = val(di) > 0 ? T[(-q2[2]+sqrt(di))/2, (-q2[2]-sqrt(di))/2] : T[]; (; F, Xp, k, q2, di, ta, V, y=T[y1, K.y2, K.y3, K.y4], q, P=K.P)
end
