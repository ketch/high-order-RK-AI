# Left ends of type S whose first eight stages are those of the order-15 left half (../../checks/dirk_order15/CHECK.md, Section 2): th = 0, evaluations at stages 5, 7, 8.
# Then m is supported on stages 2, 3, 4, 6, and (M) holds automatically (NOTES.md, Section 5).   g (6) = a, c7, c8, c9, k10, c10
@isdefined(chain) || include("leftS.jl")
"a, c7, c8 -> p (9) for first8 (k3, k4 given)"
function t6p(a::S, x, y, k3, k4) where S
    o = zero(S); ea = evp(a,7); ex = evp(x,7); ey = evp(y,7); l(e,f) = dot(e[1:length(f)],f); B = compl([ea[1:4] compJ(ea[1:5])])                                                    # U(4): f(a) = (Jf)(a) = 0
    r(i) = (f = B[:,i]; Jf = Jv(f); J2 = Jv(Jf); (l(ea,J2),l(ex,Jf),l(ex,J2))); A1 = r(1); A2 = r(2); d = A1[1]*A2[2]-A1[2]*A2[1]; s7 = (A1[3]*A2[2]-A1[2]*A2[3])/d; k6 = (A1[1]*A2[3]-A1[3]*A2[1])/d
    n6 = compJ(ex[1:6])-s7*compJ(ea[1:6]); n7 = ex[1:5]-s7*ea[1:5]; B = compl([ea[1:5] unit(n6) unit(n7)]); q(i) = (f = B[:,i]; Jf = Jv(f); (l(ea,Jf),l(ey,f),l(ey,Jf))); A1 = q(1); A2 = q(2); d = A1[1]*A2[2]-A1[2]*A2[1]; k8 = (A1[1]*A2[3]-A1[3]*A2[1])/d
    S[a,o,k3,k4,k6,x-k6,x,k8,y]
end
gp(g::AbstractVector{S}; k3=S(.1), k4=S(.15)) where S = [t6p(g[1],g[2],g[3],k3,k4); g[4:6]]                                     # p[1:12]
"w = (g, x1, x2, al)"
chainT(w; full=false) = (p = gp(w[1:6]); chain([p[1:2];p[5:12];w[7:9]];full=full))
