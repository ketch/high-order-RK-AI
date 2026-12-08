# t17.jl: order 17 with 36 stages.  Left part: opening (10,0) (opens.jl), live stages 12..15 (w1..w4, order 7), 16..19 (order 8, functional delta_w - sum_i t_i delta_wi); right part: I alpha with 17 reflected stages.
# Unknowns u[1:27]: d, w4, w5, s5, w6, s6(2), w7, s7(3), w8, t8(4) (units of d for the nodes) | c, D, X | r2, r3, x6, x8, x10, th, w', w''.   Equations: 9 (join) + 10 (sum b t_p t_q = 0)
include("o31.jl")
const IQ = [(p, q) for p in 1:4 for q in p:4]
"live nodes w1..w8 (true scale) and the values t_p (4 x 8)"
function live17(wr, u::Vector{T}) where T
    d = u[1]; w = T[T.(wr); u[2]]; o = one(T); z = zero(T); P = Matrix{T}(I, 4, 4); f = T[z,o]; for x in w; f = pmul(T[-x,o], f); end; nod = copy(w); k = 2; U = [f, T[z;f], T[z;z;f]]                     # U_7 = t Pi4 P_2
    for j in 1:4
        x = u[k+1]; ng = 4-j; fr = u[k+2:k+1+4-ng]; k += 1+4-ng
        t = zeros(T, 4); for i in 1:4-ng; t[i] = fr[i]; end                                                     # the first 4-ng values are free, the last ng follow from F(x) = sum t_i F(w_i), F in J U_7
        if ng > 0; F = [Jp(g) for g in U]; M = T[ev(g, w[i]) for g in F, i in 4-ng+1:4]; b = T[ev(g, x)-sum((t[i]*ev(g, w[i]) for i in 1:4-ng), init=z) for g in F]; s = gsolve(M, reshape(b, ng, 1)); for i in 1:ng; t[4-ng+i] = s[i]; end; end
        P = hcat(P, t); push!(nod, x); if length(U) > 1; v = [ev(g, x) for g in U]; p = argmax(abs.(val.(v))); U = [pad(U[i], 8)-v[i]/v[p]*pad(U[p], 8) for i in eachindex(U) if i != p]; end
    end
    nod*d, P
end
"polynomials T_p of degree 8 with T_p(0) = 0, values P[p,:] at the nodes: basis of U_8 of the left part"
function Tpol(nod::Vector{T}, P) where T; s = gsolve(T[x^k for x in nod, k in 1:8], permutedims(P)); [T[zero(T); s[:,p]] for p in 1:4]; end
det4(M) = (d = zero(M[1]); for (p, s) in (((1,2,3,4),1),((1,2,4,3),-1),((1,3,2,4),-1),((1,3,4,2),1),((1,4,2,3),1),((1,4,3,2),-1),((2,1,3,4),-1),((2,1,4,3),1),((2,3,1,4),1),((2,3,4,1),-1),((2,4,1,3),-1),((2,4,3,1),1),((3,1,2,4),1),((3,1,4,2),-1),((3,2,1,4),-1),((3,2,4,1),1),((3,4,1,2),1),((3,4,2,1),-1),((4,1,2,3),-1),((4,1,3,2),1),((4,2,1,3),1),((4,2,3,1),-1),((4,3,1,2),-1),((4,3,2,1),1)); d += s*M[1,p[1]]*M[2,p[2]]*M[3,p[3]]*M[4,p[4]]; end; d)
const SA = 1e3
nrow(v) = v/sqrt(sum(abs2, val.(v)))
function join9(wr, u::Vector{T}) where T
    nod, P = live17(wr, u[1:16]); L = nz.(Tpol(nod, P)); c, D, X = u[17:19]; A = rowsR(c, D); g = A[4]; a = nz(Jp(g)); b = nz(T[0;g]-X*[g;zero(T)]); pa(f) = T[pair(f, l) for l in L]; M = permutedims(reduce(hcat, [nrow(pa(f)) for f in A])); T[pa(a)*SA; pa(b)*SA; det4(M)]
end
"middle stages of the right part, as mid31 of o31.jl but for a given basis L"
function midL(L::Vector{Vector{T}}, c, D) where T
    A = rowsR(c, D); M = T[pair(f, l) for f in A, l in L]; S = [maximum(abs(val(M[i,k])) for k in 1:4) for i in 1:4]; M = M./S; R = M[[1,2,4],:]; mn = [abs(val(det(R[:,[q for q in 1:4 if q != k]]))) for k in 1:4]; k = argmax(mn); q = [i for i in 1:4 if i != k]; s = gsolve(R[:,q], hcat(-R[:,k:k], Matrix{T}(I,3,3))); el(x, f) = (u = zero(L[1]); for i in 1:3; u += x[i]*L[q[i]]; end; u+f*L[k]); hs = el(s[:,1], one(T))
    u1, u2, u4 = [el(s[:,i+1], zero(T))*inv(T(S[(1,2,4)[i]])) for i in 1:3]; p0 = pair(A[3], u1); p1 = pair(A[3], u2); di = p1^2+4p0; val(di) > 0 || return nothing; r = sqrt(di); a, b = (p1+r)/2, (p1-r)/2; hs, (u1+a*u2, u1+b*u2), u4, c*a, c*b
end
function state(wr, u::Vector{T}, full=false) where T
    nod, P = live17(wr, u[1:16]); TP = Tpol(nod, P); L = nz.(TP); c, D, X = u[17:19]; m = midL(L, c, D); m === nothing && throw(DomainError(0)); H = right31(T[zeros(T, 6); c; D; X], u[20:27], (nothing, m...), full); nod, P, TP, H
end
"sum b t_p t_q (ten values) and scales; b, t at the right stages"
function trees17(wr, u::Vector{T}; all=false) where T
    nod, P, TP, H = state(wr, u); c = u[17]; th = u[25]; nr = 17; q = inv(1-th); R = [i for i in eachindex(H.ord) if H.ord[i] >= 7]; rw(r) = (x = pad(H.rows[r], nr); a = x[4]-th*q*x[5]; b = q*x[5]; x[4] = a; x[5] = b; x)
    P0 = T[0,1]; for x in nod; P0 = pmul(T[-x,1], P0); end; fs = [P0, TP...]; B = T[pair(T[l == k ? 1 : 0 for l in 0:k], f)/c^k for k in 0:7, f in fs]; M = T[H.fun[r][k+1] for k in 0:7, r in R]; s = gsolve(M, B); W = permutedims(reduce(hcat, [rw(r) for r in R])); V = permutedims(s)*W                # rows of Pi0, T_1..T_4
    y = T[1-c*x for x in H.c]; b = T[V[1,i]/ev(P0, y[i]) for i in 1:nr]; t = T[ev(TP[p], y[i])-V[1+p,i]/b[i] for p in 1:4, i in 1:nr]; N = 9; nd = T[0; nod]
    bl = gsolve(T[x^k for k in 0:8, x in nd], reshape(T[one(T)/(k+1)-sum(b[i]*y[i]^k for i in 1:nr) for k in 0:8], 9, 1))[:,1]; res = T[]; scl = Float64[]
    for (p, r) in IQ; te = T[bl[2:9].*P[p,:].*P[r,:]; b.*t[p,:].*t[r,:]]; push!(res, sum(te)); push!(scl, Float64(sum(abs.(val.(te))))); end; all ? (res, scl, (b=[bl; b], n=[nd; y], H=H, t=t)) : (res, scl)
end
