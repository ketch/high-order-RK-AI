# lev17.jl: the right half of the 36-stage structure as a chain of levels (../order16_31/NOTES.md, Section 2), with Pi0 of degree 9 and T_1..T_4.  Variable z = s/c.  Generic arithmetic.
include("t17.jl")
const ITrees = IQ
struct Lv{T}; c::T; D::T; P0::Vector{T}; rel::Vector{T}; Kd::Matrix{T}; al::Vector{T}; sE::Vector{T}; KE::Matrix{T}; fE::Vector{T}; ho::Matrix{T}; end
apf(n, f) = sum(n[i]*f[i] for i in eachindex(f))
function setup17(wr, v::Vector{T}) where T
    nod, P = live17(wr, v[1:16]); TP = Tpol(nod, P); c, D, X = v[17:19]; m = midL(nz.(TP), c, D); m === nothing && throw(DomainError(0)); hs, ha, h17, a, b = m; o = one(T); z = zero(T); P0 = T[0,1]; for x in nod; P0 = pmul(T[-x,o], P0); end
    fn(x) = T[pair(T[l == k ? o : z for l in 0:k], x)/c^k for k in 0:9]; d0 = D0(T,0); r9 = Dv(o,2)+D*D0(T,2); d3 = Dv(o,3); o3 = D0(T,3)+12(D+1)*D0(T,1); r11 = d3+D*o3; S = dualbasis(D); N = [(q = S*T[k+4 == l ? o : z for l in 1:7]; T[k == 0 || k > 7 ? z : q[k] for k in 0:9]) for k in 0:2]; mul1(f) = T[f[2:end]; z]
    B = T[q[i] for i in 1:7, q in (d0, r9, d3, o3)]; R = hcat([x[1:7] for x in (N[3], mul1(N[1]), mul1(N[2])-N[1], mul1(N[3])-N[2])]...); s = gsolve(B, R); e1 = maximum(abs.(val.(B*s-R))); v0 = vom(D)[1]; y = fn(nz(hs)); al = T[apf(y, [zeros(T,k); v0]) for k in 0:3]
    E = [fn(nz(h)) for h in (ha[1], ha[2], h17)]; b8() = T[q[i] for i in 1:8, q in (d0, r11, N[1], N[2], N[3], E...)]; q = gsolve(b8(), reshape(mul1(E[3])[1:8], 8, 1)); E[3] += q[6]/(X/c-a/c)*E[1]+q[7]/(X/c-b/c)*E[2]; B8 = b8(); KE = gsolve(B8, hcat([mul1(q)[1:8] for q in E]...)); sE = T[a/c, b/c, X/c]
    e2 = maximum(abs(val(KE[5+i,j]-(i == j ? sE[j] : z))) for i in 1:3, j in 1:3); ho = gsolve(B8, hcat([fn(h)[1:8] for h in (P0, TP...)]...)); Lv{T}(c, D, P0, s[:,1], permutedims(s[:,2:4]), al, sE, permutedims(KE[1:5,:]), T[q[1] for q in E], permutedims(ho)), Float64(e1), Float64(e2)
end
"values of the rows Pi0, T_1..T_4 at a virtual stage z (sources e1, e5, rows a = (d1,o1), f1)"
function chain(G::Lv, z, e1, e5, a, f1, k8, k10, K)
    D = G.D; c2(k, x, y) = (M11 = 1-D*k/12; M12 = D*k/12; M21 = k/12; M22 = -k/12; q = (z-M11)*(z-M22)-M12*M21; (((z-M22)*x+M12*y)/q, (M21*x+(z-M11)*y)/q)); r = e5-e1-(a[1]+a[2])/2; b = c2(k8, 2a[1]-D*k8*r, 2a[2]+k8*r); r = a[1]+D*a[2]-(b[1]+b[2])/2; c = c2(k10, 3b[1]-D*k10*r, 3b[2]+12(D+1)*e1+k10*r)
    s = (e1, b[1]+D*b[2], c[1], c[2]); R = -sum(G.rel[i]*s[i] for i in 1:4); g = [sum(G.Kd[k,i]*s[i] for i in 1:4)+K[k]*R for k in 1:3]; n2 = (g[1]+z*g[2]+z^2*g[3])/(z^3-K[3]*z^2-K[2]*z-K[1]); n1 = (z-K[3])*n2-g[3]; n0 = z*n1-g[2]-K[2]*n2; r11 = c[1]+D*c[2]; w = (e1, r11, n0, n1, n2)
    E = [(f1*G.fE[j]+sum(G.KE[j,i]*w[i] for i in 1:5))/(z-G.sE[j]) for j in 1:3]; [sum(G.ho[p,i]*w[i] for i in 1:5)+sum(G.ho[p,5+j]*E[j] for j in 1:3) for p in 1:5]
end
gz(G, z, k8, k10, K) = chain(G, z, zero(z), zero(z), (-G.D/(z-1), 1/z), zero(z), k8, k10, K)
kap(D, x) = -12*x*partner(D, x)
function K3(G, w1, w2); s, p = w1+w2, w1*w2; a = G.al; p0 = (a[4]-s*a[3]+p*a[2])/(a[3]-s*a[2]+p*a[1]); [p*p0, -(p+s*p0), s+p0], p0; end
phi(D, k6, s, p, z) = k6*((1-s+2*p)*z-p)/(12z*(z-1)*(z^2-(1-k6*(D+1)/12)*z-k6/12)*(z^2-s*z+p))
