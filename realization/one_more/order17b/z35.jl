# z35.jl: 35 stages.  Left part of type (9,1) with three live stages of order 7 (../order16/NOTES.md, Section 3; al = 3) and four stages of order 8: 18 stages; right part I alpha with 17 reflected stages.
# One of the stages 12, 13, 14 (index de = 2, 3, 4 in the list x, W1, W2, w3) gets the weight 0.
# v[1:13] = x, xi, z1, W1, w3, y5, y6, y7, y8, p8, c, D, X.   Equations: 2 (stage 15) + 1 (stage 16) + 9 (join)
include("t17.jl"); include("o91only.jl")
function left35(v::Vector{T}, de) where T
    w, t, O = left91(v[1:5]); U = nz.(U7t(w, t)); lv = [i for i in 1:4 if i != de]; P = Matrix{T}(I, 4, 4); nod = copy(w); rs = T[]; o = one(T)
    for j in 1:4
        y = v[5+j]; F = [Jp(f) for f in U]; M = vcat(permutedims(T[(w[p]-y)*t[p] for p in lv]), T[ev(f, w[p]) for f in F, p in lv]); b = T[zero(T); [ev(f, y) for f in F]]; q = y^2*prod(y-w[p] for p in lv); x = zeros(T, 4)
        if j <= 3; s = gsolve(M[1:3,:], reshape(b[1:3], 3, 1)); x[lv] = s[:,1]; for i in 4:length(b); push!(rs, .1*(b[i]-sum(M[i,k]*s[k] for k in 1:3))/q); end
        else; p8 = v[10]; s = gsolve(M[:,2:3], reshape(T[b[i]-M[i,1]*p8 for i in 1:2], 2, 1)); x[1] = p8; x[lv[2:3]] = s[:,1]; end
        P = hcat(P, x); push!(nod, y); if length(U) > 1; e = [ev(g, y)-sum(x[p]*ev(g, w[p]) for p in lv) for g in U]; k = argmax(abs.(val.(e))); U = [U[i]-e[i]/e[k]*U[k] for i in eachindex(U) if i != k]; U = nz.(U); end
    end
    nod, P, t, rs
end
function eq35(v::Vector{T}, de) where T
    nod, P, t, rs = left35(v, de); L = nz.(Tpol(nod, P)); c, D, X = v[11:13]; A = rowsR(c, D); g = A[4]; a = nz(Jp(g)); b = nz(T[0;g]-X*[g;zero(T)]); pa(f) = T[pair(f, l) for l in L]; M = permutedims(reduce(hcat, [nrow(pa(f)) for f in A])); T[10rs; pa(a)*SA; pa(b)*SA; det4(M)]
end
"weights and the four defects t_p at all live stages: left 1, x, W1, W2, w3, y5..y8, then 1'..17'"
function cols35(nod::Vector{T}, P, c, D, X, h::Vector{T}) where T
    TP = Tpol(nod, P); m = midL(nz.(TP), c, D); m === nothing && throw(DomainError(0)); H = right31(T[zeros(T, 6); c; D; X], h, (nothing, m...), false); th = h[6]; nr = 17; q = inv(1-th); R = [i for i in eachindex(H.ord) if H.ord[i] >= 7]; rw(r) = (x = pad(H.rows[r], nr); a = x[4]-th*q*x[5]; b = q*x[5]; x[4] = a; x[5] = b; x)
    P0 = T[0,1]; for x in nod; P0 = pmul(T[-x,1], P0); end; fs = [P0, TP...]; B = T[pair(T[l == k ? 1 : 0 for l in 0:k], f)/c^k for k in 0:7, f in fs]; M = T[H.fun[r][k+1] for k in 0:7, r in R]; s = gsolve(M, B); W = permutedims(reduce(hcat, [rw(r) for r in R])); V = permutedims(s)*W
    y = T[1-c*x for x in H.c]; b = T[V[1,i]/ev(P0, y[i]) for i in 1:nr]; t = T[ev(TP[p], y[i])-V[1+p,i]/b[i] for p in 1:4, i in 1:nr]; nd = T[0; nod]
    bl = gsolve(T[x^k for k in 0:8, x in nd], reshape(T[one(T)/(k+1)-sum(b[i]*y[i]^k for i in 1:nr) for k in 0:8], 9, 1))[:,1]; (b=[bl; b], n=[nd; y], t=hcat(zeros(T, 4), P, t), m=m, res=H.res)
end
start35(g) = (r(a, b) = a+(b-a)*rand(g); [r(.1,1.2); r(.2,1.8); r(-.3,1.5); r(-.3,1.5); r(-.3,1.3); r(-.3,1.3); r(-.3,1.3); r(-.3,1.3); r(-.3,1.3); randn(g); r(.1,.8); .3randn(g); r(-.5,1.)])
const HH0 = [.31,.83,.43,1.3,.71,.6,.37,1.17]
function info35(v, de)
    c, D, X = v[11:13]; (.03 < abs(c) < 3 && 1e-3 < abs(D) < 8 && abs(D+1) > 1e-3 && abs(X) < 3 && maximum(abs.(v)) < 100) || return nothing; nod, P, t, = left35(v, de); m = midL(nz.(Tpol(nod, P)), c, D); m === nothing && return nothing; d = v[1]/v[2]
    a = [0; 1; nod; 1 .- [m[4], m[5], X, c]]; gp = minimum(abs(a[i]-a[k]) for i in eachindex(a) for k in 1:i-1); q = cols35(nod, P, c, D, X, typeof(c).(HH0)); mo = maximum(abs(sum(q.b.*q.n.^k)-one(c)/(k+1)) for k in 9:16)/maximum(abs.(q.b)); bl = [q.b[i] for i in eachindex(q.b) if i-1 != de]
    (gap=Float64(gp), mb=Float64(minimum(abs.(bl))), Mb=Float64(maximum(abs.(bl))), dead=Float64(abs(q.b[1+de])), mo=Float64(mo), P=Float64(maximum(abs.(P))), d=Float64(d), nod=round.(Float64.(nod), digits=4))
end
