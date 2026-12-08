# lev.jl: the right half of the 31-stage structure as a chain of levels (NOTES.md, Section 2).  Variable s/c =: z.
# Levels: A = rows (d1,o1), B = (d2,o2), C = (d3,o3+12(D+1)o1), D = (N0,N1,N2), E = three rows of order 8.   k6 = -12 x6 x7, k8 = -12 x8 x9, k10 = -12 x10 x11,
# q12(z) = (z-w')(z-w'')(z-p0) = z^3 - K2 z^2 - K1 z - K0 with the linear relation al3 = K2 al2 + K1 al1 + K0 al0.
include("nl31r.jl")
struct Lev{T}
    c::T; D::T; nd::Vector{T}; P0::Vector{T}; TP::Vector{Vector{T}}; LP::Vector{Vector{T}}   # live left nodes, Pi0, T_1, T_2 (polynomials in t), t_p at the left nodes
    rel::Vector{T}; Kd::Matrix{T}; al::Vector{T}       # N2 = rel.(e1,r9,d3,ot3) on P_6; N_k s = N_{k-1} + Kd[k,:].(...); al[1:4] = hs(z^k v0), k = 0..3
    sE::Vector{T}; KE::Matrix{T}; fE::Vector{T}        # level E: nodes, coefficients on (e1,r11,N0,N1,N2), values on 1
    ho::Matrix{T}                                      # rows Pi0, T1, T2 (3 x 8) in terms of (e1,r11,N0,N1,N2,E1,E2,E3)
end
apf(n, f) = sum(n[i]*f[i] for i in eachindex(f))
function setup(v::Vector{T}, cs) where T
    (nod, P, Q), hs, ha, h17, a, b = mid31(v, cs); c, D, X = v[7:9]; o = one(T); z = zero(T); nd = T[z; nod]; n = length(nd)
    P0 = T[o]; for x in nd; P0 = pmul(P0, T[-x,o]); end
    V = T[x^k for x in nd, k in 0:n-1]; s = gsolve(V, hcat(T[z;P], T[z;Q])); TP = [s[:,1], s[:,2]]
    fn(x) = T[pair(T[l == k ? o : z for l in 0:k], x)/c^k for k in 0:9]
    d0 = D0(T,0); r9 = Dv(o,2)+D*D0(T,2); d3 = Dv(o,3); o3 = D0(T,3)+12(D+1)*D0(T,1); r11 = d3+D*o3
    S = dualbasis(D); N = [(q = S*T[k+4 == l ? o : z for l in 1:7]; T[k == 0 || k > 7 ? z : q[k] for k in 0:9]) for k in 0:2]
    B = T[q[i] for i in 1:7, q in (d0, r9, d3, o3)]; mul1(f) = T[f[2:end]; z]                      # functional f(z .)
    R = hcat([x[1:7] for x in (N[3], mul1(N[1]), mul1(N[2])-N[1], mul1(N[3])-N[2])]...); s = gsolve(B, R); e1 = maximum(abs.(val.(B*s-R)))
    v0 = vom(D)[1]; y = fn(nz(hs)); al = T[apf(y, [zeros(T,k); v0]) for k in 0:3]
    E = [fn(nz(h)) for h in (ha[1], ha[2], h17)]; B8 = T[q[i] for i in 1:8, q in (d0, r11, N[1], N[2], N[3], E...)]; m = gsolve(B8, reshape(mul1(E[3])[1:8], 8, 1)); E[3] += m[6]/(X/c-a/c)*E[1]+m[7]/(X/c-b/c)*E[2]      # level E diagonal
    B8 = T[q[i] for i in 1:8, q in (d0, r11, N[1], N[2], N[3], E...)]; KE = gsolve(B8, hcat([mul1(q)[1:8] for q in E]...)); sE = T[a/c, b/c, X/c]
    e2 = maximum(abs(val(KE[5+i,j]-(i == j ? sE[j] : z))) for i in 1:3, j in 1:3); ho = gsolve(B8, hcat([fn(h)[1:8] for h in (P0, TP[1], TP[2])]...))
    Lev{T}(c, D, nd, P0, TP, [T[z;P], T[z;Q]], s[:,1], permutedims(s[:,2:4]), al, sE, permutedims(KE[1:5,:]), T[q[1] for q in E], permutedims(ho)), Float64(e1), Float64(e2)
end
"values of the rows Pi0, T1, T2 at z for the sources e1, e5 and the rows a = (d1,o1); f1 = 1: generating function sum_i row_i/(z-sigma_i)"
function chain(G::Lev, z, e1, e5, a, f1, k8, k10, K)
    D = G.D; c2(k, x, y) = (M11 = 1-D*k/12; M12 = D*k/12; M21 = k/12; M22 = -k/12; q = (z-M11)*(z-M22)-M12*M21; (((z-M22)*x+M12*y)/q, (M21*x+(z-M11)*y)/q))
    r = e5-e1-(a[1]+a[2])/2; b = c2(k8, 2a[1]-D*k8*r, 2a[2]+k8*r); r = a[1]+D*a[2]-(b[1]+b[2])/2; c = c2(k10, 3b[1]-D*k10*r, 3b[2]+12(D+1)*e1+k10*r)
    s = (e1, b[1]+D*b[2], c[1], c[2]); R = -sum(G.rel[i]*s[i] for i in 1:4); g = [sum(G.Kd[k,i]*s[i] for i in 1:4)+K[k]*R for k in 1:3]
    # z n0 = g0 + K0 n2, z n1 = n0 + g1 + K1 n2, z n2 = n1 + g2 + K2 n2
    n2 = (g[1]+z*g[2]+z^2*g[3])/(z^3-K[3]*z^2-K[2]*z-K[1]); n1 = (z-K[3])*n2-g[3]; n0 = z*n1-g[2]-K[2]*n2; r11 = c[1]+D*c[2]; w = (e1, r11, n0, n1, n2)
    E = [(f1*G.fE[j]+sum(G.KE[j,i]*w[i] for i in 1:5))/(z-G.sE[j]) for j in 1:3]; [sum(G.ho[p,i]*w[i] for i in 1:5)+sum(G.ho[p,5+j]*E[j] for j in 1:3) for p in 1:3]
end
"parameters k6, k8, k10, K of the hidden nodes"
kap(D, x) = -12*x*partner(D, x)
function hid(G::Lev, k)                                 # k = r2, r3, x6, x8, x10, w', w''
    s, p = k[6]+k[7], k[6]*k[7]; a = G.al; p0 = (a[4]-s*a[3]+p*a[2])/(a[3]-s*a[2]+p*a[1]); kap(G.D, k[3]), kap(G.D, k[4]), kap(G.D, k[5]), [p*p0, -(p+s*p0), s+p0], p0
end
"k6, s = r2+r3, p = r2 r3 enter only through this function"
function phi(D, k6, s, p, z); k6*((1-s+2*p)*z-p)/(12z*(z-1)*(z^2-(1-k6*(D+1)/12)*z-k6/12)*(z^2-s*z+p)); end
