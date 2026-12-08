# Reduced equations for DIRK methods of order 15 with 23 stages (NOTES.md, Sections 2 to 4).  Generic in the number type (Float64, BigFloat, dual numbers).
# Polynomials in t*P: coordinates in the basis phi_k = t p_k(t), p_k orthonormal for the weight t(1-t) on [0,1]; t*P_{j-1} = first j coordinates.
# In this basis <f(1-t) g(t)> = sum (-1)^k f_k g_k.  Functionals nu with nu(1) = 0: values on phi_k.
module C15
using LinearAlgebra, ForwardDiff
const N = 10
function tables()
    setprecision(BigFloat, 1200) do
        B = BigFloat; ip(f,g) = sum(f[i]*g[k]*(B(1)/(i+k)-B(1)/(i+k+1)) for i in 1:length(f), k in 1:length(g))   # f,g coefficients of 1,t,..
        P = Vector{Vector{B}}()
        for n in 1:N+1
            v = zeros(B,N+1); v[n] = 1
            for _ in 1:2, b in P; v -= ip(v,b)*b; end
            push!(P, v/sqrt(ip(v,v)))
        end
        co(f) = [ip(f,b) for b in P]
        T = zeros(B,N+1,N); Jm = zeros(B,N+1,N); I0 = zeros(B,N); I1 = zeros(B,N); Mo = zeros(B,N,N)
        for k in 1:N
            f = P[k]; T[:,k] = co([B(0); f[1:N]]); Jm[:,k] = co([B(0); [f[i]/(i+1) for i in 1:N]])
            I0[k] = sum(f[i]/(i+1) for i in 1:N)                       # <phi_k>
            I1[k] = sum(f[i]*(B(1)/(i+1)-B(1)/(i+2)) for i in 1:N)      # <(1-t) phi_k>
            Mo[:,k] = f[1:N]                                         # coefficient of t^i in phi_k
        end
        (T, Jm, I0, I1, Mo)
    end
end
const TB = tables()
const CACHE = Dict{Any,Any}()
tab(::Type{T}) where T = get!(CACHE, (T, T==BigFloat ? precision(BigFloat) : 0)) do; map(x->T.(x), TB); end
basetype(::Type{T}) where T = T
basetype(::Type{ForwardDiff.Dual{G,V,M}}) where {G,V,M} = basetype(V)
"orthonormal basis of the complement of the columns of A (Householder)"
function compl(A0::Matrix{S}) where S
    A = copy(A0); n, k = size(A); Q = Matrix{S}(I, n, n)
    for j in 1:k
        s = sqrt(sum(abs2, @view A[j:n,j])); a = A[j,j]; al = a > 0 ? -s : s
        v = A[j:n,j]; v[1] -= al; vv = sum(abs2, v); vv == 0 && continue
        for c in j:k; d = 2*dot(v, @view A[j:n,c])/vv; for i in j:n; A[i,c] -= d*v[i-j+1]; end; end
        for c in 1:n; d = zero(S); for i in j:n; d += Q[c,i]*v[i-j+1]; end; d = 2d/vv; for i in j:n; Q[c,i] -= d*v[i-j+1]; end; end
    end
    Q[:, k+1:n]
end
"least squares solution (Householder), several right sides"
function lsq(A0::Matrix{S}, b0::Matrix{S}) where S
    A = copy(A0); b = copy(b0); n, k = size(A)
    for j in 1:k
        s = sqrt(sum(abs2, @view A[j:n,j])); a = A[j,j]; al = a > 0 ? -s : s
        v = A[j:n,j]; v[1] -= al; vv = sum(abs2, v)
        if vv != 0
            for c in j:k; d = 2*dot(v, @view A[j:n,c])/vv; for i in j:n; A[i,c] -= d*v[i-j+1]; end; end
            for c in 1:size(b,2); d = 2*dot(v, @view b[j:n,c])/vv; for i in j:n; b[i,c] -= d*v[i-j+1]; end; end
        end
    end
    for c in 1:size(b,2), j in k:-1:1
        for l in j+1:k; b[j,c] -= A[j,l]*b[l,c]; end
        b[j,c] /= A[j,j]
    end
    b[1:k,:]
end
hc(vs) = reduce(hcat, vs)
trunc_(v, j) = v[1:j]
ker(nus, j) = compl(hc([trunc_(v,j) for v in nus]))                    # common kernel in tP_{j-1}
function evp(x::S, n) where S                                           # phi_k(x), k < n
    Mo = tab(basetype(S))[5]; pw = [x^i for i in 1:N]; [sum(Mo[i,k]*pw[i] for i in 1:k) for k in 1:n]
end
unit(v) = v/sqrt(sum(abs2,v))
normcols(M) = hc([unit(M[:,c]) for c in 1:size(M,2)])
struct Half{S}; nu::Vector{Vector{S}}; x::Vector{S}; k::Vector{S}; E::Vector{S}; u::Vector{S}; U::Matrix{S}; s7::S; s8::S; end
const ORD = [99,2,3,4,5,5,6,6,7,7,7,8]
"stages 9, 10, 11 (orders 7); nu[5..8] given"
function tail!(nu, x, k, E, x9, k10, x10, k11, x11)
    S = eltype(nu[8]); T, Jm = tab(basetype(S))[1:2]; JJ(U,j) = Jm[1:j+1,1:j]*U; TT(U,j,z) = (R = T[1:j+1,1:j]*U; R[1:j,:] .-= z*U; R); KK(U,j,ka) = (R = JJ(U,j); R[1:j,:] .-= ka*U; R)
    u5 = ker(nu[5:8], 5)[:,1]; Ju = unit(Jm[1:6,1:5]*u5); G = ker(nu[7:8], 6); H = ker([nu[7],nu[8],Ju], 6)
    V = normcols([JJ(G,6) TT(H,6,x9)]); n9 = compl(V[:,1:6])[:,1]; push!(E, dot(n9, V[:,7])); push!(nu, n9)
    B = ker(nu[7:9], 6); V = normcols([KK(B,6,k10) TT(B,6,x10)]); n10 = compl([n9 V[:,1:5]])[:,1]; push!(E, dot(n10, V[:,6])); push!(nu, n10)
    B = ker(nu[7:10], 6); V = normcols([KK(B,6,k11) TT(B,6,x11)]); n11 = compl([n9 n10 V])[:,1]; push!(nu, n11)
    append!(x, [x9,x10,x11]); append!(k, [zero(S),k10,k11])
    ker(nu[7:11], 6)[:,1], ker(nu[9:11], 7)
end
"left half: a=c5, c7, c8, c9, k10, c10, k11, c11"
function left(p::AbstractVector{S}) where S
    a, x, y, x9, k10, x10, k11, x11 = p; T, Jm = tab(basetype(S))[1:2]; o = zero(S)
    k6 = x*(x-a)/(3*(2x-a)); s7 = x^4*(5a^2-6a*x+2x^2)/(a^5*(2x-a))
    ea, ex, ey = evp(a,7), evp(x,7), evp(y,7); Ja(n) = Jm[1:n+1,1:n]'*ea[1:n+1]; Jx(n) = Jm[1:n+1,1:n]'*ex[1:n+1]
    n5 = ea[1:5]; n6 = Jx(5)-s7*Ja(5); n7 = ex[1:6]-s7*ea[1:6]
    B = ker([n5,n6,n7], 5); JB = Jm[1:6,1:5]*B; s = lsq([JB'*ea[1:6] B'*ey[1:5]], reshape(JB'*ey[1:6],:,1)); s8, k8 = s[1], s[2]
    n8 = ey[1:6]-s8*ea[1:6]; nu = [S[],S[],S[],S[],n5,n6,unit(n7),unit(n8)]; E = S[]
    xs = [o,o,o,o,a,x-k6,x,y]; ks = [o,o,o,o,o,k6,o,k8]
    u, U = tail!(nu, xs, ks, E, x9, k10, x10, k11, x11)
    Half(nu, xs, ks, E, u, U, s7, s8)
end
"right half (reflected variable): xi, th, k6, x6, x7, k8, x8, x9, k10, x10, k11, x11; k3, k4"
function right(p::AbstractVector{S}, k3::S, k4::S) where S
    xi, th, k6, x6, x7, k8, x8, x9, k10, x10, k11, x11 = p; T, Jm, _, _, Mo = tab(basetype(S)); o = zero(S)
    JJ(U,j) = Jm[1:j+1,1:j]*U; TT(U,j,z) = (R = T[1:j+1,1:j]*U; R[1:j,:] .-= z*U; R); KK(U,j,ka) = (R = JJ(U,j); R[1:j,:] .-= ka*U; R)
    a = S[one(S)]; for j in 1:4; push!(a, xi*a[j]/(j+1-th)); end
    f = 1; m5 = S[]; for j in 1:5; f *= j; push!(m5, a[j]*f); end                                  # nu5(t^j)
    n5 = Mo[1:5,1:5]'*m5
    n4 = Jm[1:5,1:4]'*n5; n3 = Jm[1:4,1:3]'*n4-k4*n4[1:3]; n2 = Jm[1:3,1:2]'*n3-k3*n3[1:2]
    s = lsq([n3[1:2] n2[1:2]], reshape(T[1:3,1:2]'*n3[1:3],:,1)); Jn2 = Jm[1:2,1]'*n2[1:2]; k2 = Jn2/n2[1]
    xs = [o, 2k2, s[1], xi+(th-1)*k4, xi]; ks = [o,k2,k3,k4,o]
    nu = [S[], unit(n2), unit(n3), unit(n4), unit(n5)]; E = S[]
    B = ker([n4[1:4], n5], 4); V = normcols([KK(B,4,k6) TT(B,4,x6)]); n6 = compl([nu[5] V[:,1:3]])[:,1]; push!(E, dot(n6,V[:,4])); push!(nu, n6)
    u4 = ker([n4,n5,n6], 4)[:,1]; Ju = unit(Jm[1:5,1:4]*u4); G = ker([n5,n6], 5); H = ker([n5,n6,Ju], 5)
    n7 = compl(normcols([JJ(G,5) TT(H,5,x7)]))[:,1]; push!(nu, n7)
    B = ker([n5,n6,n7], 5); n8 = compl([n7 normcols([KK(B,5,k8) TT(B,5,x8)])])[:,1]; push!(nu, n8)
    append!(xs, [x6,x7,x8]); append!(ks, [k6,o,k8])
    u, U = tail!(nu, xs, ks, E, x9, k10, x10, k11, x11)
    Half(nu, xs, ks, E, u, U, o, o)
end
"join of L (11 stages) and R (11 stages) with one explicit middle stage: residuals, node of the middle stage, B(u,v)"
function join(L::Half{S}, R::Half{S}) where S
    T, Jm = tab(basetype(S))[1:2]; sg = [isodd(k) ? 1 : -1 for k in 1:8]
    M = L.U'*(sg[1:7].*R.U); cu = L.U'*[L.u; 0]; cv = R.U'*[R.u; 0]; cJ = L.U'*unit(Jm[1:7,1:6]*L.u); cT = L.U'*(T[1:7,1:6]*L.u)
    al = M*cv; be = M'*cu; g = dot(cu, al)
    [vec(M-al*be'/g); dot(cJ, al)], dot(cT, al)/g, g
end
"rows r_s of a half (UPPER, Lemma 2'), lower triangular matrix; rows 2.. have functional nu, nu(1)=0.  `given`: rows already known"
function rows(nu, x, n; given=Dict{Int,Any}(), use=1:n)
    S = eltype(x); T = tab(basetype(S))[1]; r = zeros(S,n,n); r[1,1] = 1; t1 = evp(one(S),1)[1]        # phi_1 = t * t1
    for s in 2:n
        s in use || continue
        if haskey(given,s); r[s,:] = given[s]; continue; end
        j = ORD[s]; av = [i for i in 2:s-1 if ORD[i] >= j-1 && i in use]; mp = zeros(S,n)
        mp[1] = -nu[s][1]/t1                                                                       # -nu((t-x)1)
        if !isempty(av)
            rhs = -(T[1:j,1:j-1]'*nu[s][1:j]-x[s]*nu[s][1:j-1]); c = lsq(hc([nu[i][1:j-1] for i in av]), reshape(rhs,:,1))
            for (a,i) in enumerate(av), l in 1:i; mp[l] += c[a]*r[i,l]; end
        end
        z = zero(S); for l in 1:s-1; mp[l] == 0 && continue; m = mp[l]/(x[l]-x[s]); z += m; r[s,l] = -m; end
        r[s,s] = z
    end
    r
end
const WL = [1,5,7,8,9,10,11]
"tree equations; returns NamedTuple"
function trees(L::Half{S}, R::Half{S}, xm::S) where S
    T, Jm, I0, I1, _ = tab(basetype(S)); sg = [isodd(k) ? 1 : -1 for k in 1:8]
    g = Dict{Int,Any}(); e(i) = (v = zeros(S,11); v[i] = 1; v)
    g[5] = e(5)-e(1); g[7] = (e(7)-L.s7*e(5)+(L.s7-1)*e(1))/sqrt(sum(abs2, evp(L.x[7],6)-L.s7*evp(L.x[5],6))); g[8] = (e(8)-L.s8*e(5)+(L.s8-1)*e(1))/sqrt(sum(abs2, evp(L.x[8],6)-L.s8*evp(L.x[5],6)))
    rL = rows(L.nu, L.x, 11; given=g, use=WL)
    t = zeros(S,11); t[5] = 1; t[7] = L.s7; t[8] = L.s8; for s in 9:11; t[s] = -sum(rL[s,l]*t[l] for l in 1:s-1)/rL[s,s]; end
    h = zeros(S,11); h[8] = 1; for s in 9:11; h[s] = -sum(rL[s,l]*h[l] for l in 1:s-1)/rL[s,s]; end
    # right half with the middle stage as stage 12
    nu = [R.nu; [unit(sg[1:6].*L.u)]]; nu[12] = [nu[12]; zero(S); zero(S)]; x = [R.x; 1-xm]; r = rows(nu, x, 12)
    tp = 7:12; f = lsq(hc([nu[s][1:6] for s in tp])' |> Matrix, r[tp,:])                              # f_i in tP_5 (f_1 = 1 + ..), columns
    y = 1 .- x; nz = WL[2:7]; Lg = inv_(hc([evp(L.x[j],6) for j in nz])' |> Matrix)                      # Lagrange polynomials l_j in tP_5, columns
    rho = zeros(S,12,11); eta = zeros(S,12); T6 = T[1:6,1:6]
    for i in 1:12
        fi = f[:,i]; F = sg[1:6].*fi; W = T6'*F-y[i]*F; i == 1 && (W = W-I1[1:6])                   # <f_i(1-t)(t-y) phi_k>; y_1 = 1
        tot = zero(S)
        for (a,j) in enumerate(nz); q = dot(W, Lg[:,a]); tot += q; rho[i,j] = q/(L.x[j]-y[i]); end
        m0 = dot(fi, I0[1:6]); m1 = dot(fi, I1[1:6]); i == 1 && (m0 += 1; m1 += one(S)/2)            # <f_i(1-t)>, <f_i(1-t) t>
        rho[i,1] = (m1-y[i]*m0-tot)/(-y[i]); eta[i] = m0-sum(rho[i,:])
    end
    tr = -(rho*t); hr = -(rho*h)
    tc = tr./eta; om = f*tc                                                                       # t at the right stages; sum t_i f_i, constant part tc[1]
    u0 = -sum(f[:,i] for i in 1:12); U0 = sg[1:6].*u0                                                  # 1 - sum f_i : constant part 0
    b1 = vec(sum(rho, dims=1)); for (a,j) in enumerate(nz); b1[j] += dot(U0, Lg[:,a]); end
    b1[1] += dot(u0, I0[1:6])-sum(dot(U0,Lg[:,a]) for a in 1:6)
    scE = sqrt(sum(abs2(tc[i]*f[k,i]) for i in 1:12, k in 1:6)+tc[1]^2); H = sum(b1[j]*h[j]^2 for j in WL)+sum(hr[i]^2/eta[i] for i in 1:12); sH = sum(abs(b1[j])*h[j]^2 for j in WL)+sum(hr[i]^2/abs(eta[i]) for i in 1:12)
    (E=[tc[1]; om], tc=tc, H=H, scE=scE, sH=sH, t=t, h=h, rho=rho, eta=eta, tr=tr, hr=hr, b1=b1, y=y, f=f, rL=rL, rR=r, nuR=nu, xR=x)
end
inv_(A::Matrix{S}) where S = lsq(A, Matrix{S}(I,size(A,1),size(A,1)))
# unknowns: 1..8 left, 9..20 right, 21,22 = k3,k4 of the right half
function linres(z::AbstractVector{S}) where S
    L = left(z[1:8]); R = right(z[9:20], z[21], z[22]); j, xm, g = join(L,R); [L.E; R.E; j]
end
function all_(z::AbstractVector{S}) where S
    L = left(z[1:8]); R = right(z[9:20], z[21], z[22]); j, xm, g = join(L,R); Q = trees(L,R,xm); (lin=[L.E; R.E; j], Q=Q, xm=xm, g=g, L=L, R=R)
end
nodes(A) = [A.L.x[5:11]; A.xm; 1 .- A.R.x[1:11]]
end
