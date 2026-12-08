# x1213.jl: left end of type A (leftA.jl) in double precision: (x1, x2) and the nodes x12, x13
const XS = ((1.5796132050502343, 0.46095663949806687), (1.5796132050502343, 0.7846382), (1.089182, 0.4447237), (1.089182, 1.795724))
const LK = (0.1518079574702, 0.1518079574702, 0.157054521785, 0.157054521785)
function ld(k); p3 = pmul([0.,1.], pmul([-1.,1.], [-.5,1.])); h = Jp(sh(p3, k)); e = (72k^3-108k^2+12k+12)/(6k^4-10k^3+3k^2); [0; 1; [e*h[j+1]/(j-1) for j in 2:5]]; end
const V0L = [ld(LK[i]) for i in 1:4]
"discriminant, sum and product for x12, x13 (unit d), from five linear equations (see leftA.jl)"
function x1213(cs, x3)
    v0 = V0L[cs]; om = Jp(v0); x1, x2 = XS[cs]; bs = [tm(v0), v0, om, tm(om), Jp(om)]; y2 = tm(tm(v0)); L = [f->ev(f,x1), f->ev(f,x2), f->ev(Jp(f),x1), f->ev(Jp(f),x2), f->ev(Jp(f),x3)]
    s = [l(g) for l in L, g in bs]\[-l(y2) for l in L]; (s[1]^2-4s[2], s[1], s[2])
end
