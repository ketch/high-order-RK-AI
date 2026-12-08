# z12.jl: order 17 with 36 stages, left part of type (12,2): two of the live stages of order 7 (nodes w1..w4) get the weight 0, so only three tree equations remain (NOTES.md, Section 2).
# v[1:11] = d, w4, w6, w7, s7, w8, t8(2), c, D, X (w4..w8 in the unit d).  w5: zero of a quadratic polynomial.   pr: the two dead indices among 1..4;  sg = 1, -1: which zero.
include("t17.jl")
rr(g, a, b) = a+(b-a)*rand(g)
"live nodes w1..w8 (true scale) and the values t_p (4 x 8) with t_p = 0 at w5..w8 for p in pr"
function live12(wr, v::Vector{T}, pr, sg) where T
    d, w4, w6, w7, s7, w8, ta, tb = v[1:8]; w = T[T.(wr); w4]; o = one(T); z = zero(T); lv = [i for i in 1:4 if !(i in pr)]; a, b = w[lv[1]], w[lv[2]]
    f = T[z,o]; for x in w; f = pmul(T[-x,o], f); end; U = [f, T[z;f], T[z;z;f]]; P = Matrix{T}(I, 4, 4); nod = copy(w)
    F = [Jp(g) for g in U]; Fa = [ev(g, a) for g in F]; Fb = [ev(g, b) for g in F]; cr = [Fa[2]*Fb[3]-Fa[3]*Fb[2], Fa[3]*Fb[1]-Fa[1]*Fb[3], Fa[1]*Fb[2]-Fa[2]*Fb[1]]; G = sum(cr[i]*pad(F[i], 10) for i in 1:3)      # G(x) = x^2 (x-a)^2 (x-b)^2 * (quadratic) ; degree 8
    H = G[3:9]; for r in (a, a, b, b); n = length(H); q = zeros(T, n-1); q[n-1] = H[n]; for i in n-2:-1:1; q[i] = H[i+1]+r*q[i+1]; end; H = q; end; p = H[2]/H[3]/2; q = H[1]/H[3]; di = p^2-q; val(di) > 0 || throw(DomainError(0)); w5 = -p+sg*sqrt(di)
    for (j, x) in enumerate((w5, w6, w7, w8))
        F = [Jp(g) for g in U]; t = zeros(T, 4)
        if j <= 2; s = gsolve(T[ev(g, w[l]) for g in F, l in lv], reshape(T[ev(g, x) for g in F], length(F), 1)); t[lv[1]] = s[1]; t[lv[2]] = s[2]
        elseif j == 3; t[lv[1]] = s7; t[lv[2]] = (ev(F[1], x)-s7*ev(F[1], a))/ev(F[1], b)
        else; t[lv[1]] = ta; t[lv[2]] = tb; end
        P = hcat(P, t); push!(nod, x); if length(U) > 1; e = [ev(g, x) for g in U]; k = argmax(abs.(val.(e))); U = [pad(U[i], 8)-e[i]/e[k]*pad(U[k], 8) for i in eachindex(U) if i != k]; end
    end
    nod*d, P
end
function join12(wr, v::Vector{T}, pr, sg) where T
    nod, P = live12(wr, v, pr, sg); L = nz.(Tpol(nod, P)); c, D, X = v[9:11]; A = rowsR(c, D); g = A[4]; a = nz(Jp(g)); b = nz(T[0;g]-X*[g;zero(T)]); pa(f) = T[pair(f, l) for l in L]; M = permutedims(reduce(hcat, [nrow(pa(f)) for f in A])); T[pa(a)*SA; pa(b)*SA; det4(M)]
end
"v -> u[1:19] of t17.jl"
function tou(wr, v::Vector{T}, pr, sg) where T; nod, P = live12(wr, v, pr, sg); d = v[1]; x = nod/d; T[d; x[4]; x[5]; P[1,5]; x[6]; P[1:2,6]; x[7]; P[1:3,7]; x[8]; P[1:4,8]; v[9:11]]; end
start12(g) = [rr(g,.3,1.2); rr(g,-.3,1.3); rr(g,-.3,1.3); rr(g,-.3,1.3); randn(g); rr(g,-.3,1.3); randn(g,2); rr(g,.1,.8); .3randn(g); rr(g,-.5,1.)]
const PRS = [(i, k) for i in 1:4 for k in i+1:4]
