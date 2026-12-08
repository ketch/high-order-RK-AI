# cx31.jl SEED SECONDS OUT: complex solutions of the nine join equations for 31 stages: path tracking F(v(s)) = (1-s) F(v0), s from 0 to 1, v0 random complex
using LinearAlgebra, ForwardDiff, Random, Printf
const CB = [Float64(factorial(big(i))*factorial(big(j))//factorial(big(i+j+1))) for i in 0:17, j in 0:17]
vv(x::Real) = x; vv(x::ForwardDiff.Dual) = vv(ForwardDiff.value(x)); vv(x::Complex) = complex(vv(real(x)), vv(imag(x)))
sz(x) = (y = vv(x); abs2(y))
pm(a::Vector{T}, b::Vector{T}) where T = (r = zeros(T, length(a)+length(b)-1); for i in eachindex(a), j in eachindex(b); r[i+j-1] += a[i]*b[j]; end; r)
J(f::Vector{T}) where T = T[zero(T); [f[i]/i for i in eachindex(f)]]
E(f, x) = (r = f[end]; for i in length(f)-1:-1:1; r = r*x+f[i]; end; r)
dr(f::Vector{T}) where T = T[f[i+1]*i for i in 1:length(f)-1]
pd(f::Vector{T}, n) where T = T[i <= length(f) ? f[i] : zero(T) for i in 1:n]
struct Sing <: Exception; end
function gs!(A::Matrix{T}, n) where T
    m, nc = size(A)
    for k in 1:n
        p = k; for i in k+1:m; sz(A[i,k]) > sz(A[p,k]) && (p = i); end; sz(A[p,k]) == 0 && throw(Sing()); p != k && (for c in 1:nc; A[k,c], A[p,c] = A[p,c], A[k,c]; end)
        q = inv(A[k,k]); for c in k:nc; A[k,c] *= q; end; for i in 1:m; i == k && continue; f = A[i,k]; for c in k+1:nc; A[i,c] -= f*A[k,c]; end; end
    end
    A[:, n+1:nc]
end
"live nodes (x, w1, w2, w3) and t of the opening (9,1)"
function openC(u::Vector{T}) where T
    x, xi, z1, W1, w3 = u; o = one(T); z = zero(T); k = xi*(xi-1)*(4xi-5)/(6xi^2-15xi+10); a = k^3*(6k^2-15k+10); Q = T[z,z,xi^2,-2xi,o]
    la = zeros(T,3); mu = zeros(T,3); for i in 0:2; q = zeros(T, 5+i); q[i+1:end] = Q; dq = dr(q); la[i+1] = E(dq, k)-a*E(dq, o); mu[i+1] = E(J(q), xi); end
    pc = T[la[2]*mu[3]-la[3]*mu[2], la[3]*mu[1]-la[1]*mu[3], la[1]*mu[2]-la[2]*mu[1]]; e0 = -pc[1]/(3xi)*7/pc[3]; e1 = o
    r1 = la[3]*e1; r2 = la[2]*e0*xi-la[3]*(e0-e1*xi); dt = la[1]*la[3]-la[2]^2; b0 = (r1*la[3]-la[2]*r2)/dt; b1 = (la[1]*r2-la[2]*r1)/dt; b2 = -e1
    Ph = T[-z1*b0, -e0*xi+b0-z1*b1, e0-e1*xi+b1-z1*b2]; Cu = T[z, -e0*xi, e0-e1*xi, e1]; PW = E(Ph, W1)
    ka = -E(Cu, W1)/PW; be = -(E(dr(Cu), W1)+ka*E(dr(Ph), W1))/PW; W2 = -(e0-e1*xi+ka*Ph[3]+be*(Ph[2]-W1*Ph[3]))/(e1+be*Ph[3])-2W1
    Psi = pm(Q, Ph); JP = J(Psi); n0 = E(JP, xi); E2 = JP-pd(pm(T[-W1,o], Psi), 8); E1 = pm(Q, pm(T[W1^2,-2W1,o], T[-W2,o])); om = -E(dr(E2), W2)/E(dr(E1), W2); F = (E2+om*E1)/n0; d = x/xi
    T[x, W1*d, W2*d, w3], T[o, E(JP,W1)/n0, E(E2,W2)/n0, E(F, w3/d)]
end
mats(v::Vector{T}) where T = ((nod, t) = openC(v[1:5]); mats(nod, t, v[6:9]))
function mats(nod::Vector{T}, t, r) where T
    c, D, w1, w2 = r; o = one(T); z = zero(T); p = T[z,o]; for q in nod; p = pm(p, T[-q,o]); end
    L = zeros(T, 8, 4); L[1:6,1] = p; L[2:7,2] = p; L[3:8,3] = p                # fourth element: in tP_3, values t at the nodes
    for i in 1:4; q = T[z,o]; s = t[i]/nod[i]; for j in 1:4; j == i && continue; q = pm(q, T[-nod[j],o]); s /= nod[i]-nod[j]; end; for k in 1:5; L[k,4] += s*q[k]; end; end
    e = -12*(D+1); v0 = T[z,o,z,e/6,-e/6,e/20]; om = J(v0); R = (om, J(om), T[z;om], pm(T[w1*w2,-w1-w2,o], v0)); A = zeros(T, 4, 12)
    for (i, g0) in enumerate(R)
        g = copy(g0); q = o; for k in eachindex(g); g[k] *= q; q /= c; end; Jg = J(g)
        for l in 1:4; a = b = s = z; for m in 1:8; f = L[m,l]; h0 = h1 = h2 = z; for k in eachindex(g); h0 += g[k]*CB[k,m]; h2 += g[k]*CB[k+1,m]; end; for k in eachindex(Jg); h1 += Jg[k]*CB[k,m]; end; a += f*h0; b += f*h1; s += f*h2; end; A[i,l] = a; A[i,4+l] = b; A[i,8+l] = a-s; end
    end
    or = A[1,1:4]; s = gs!(A, 4); s[:,1:4], s[:,5:8], or
end
tr_(a) = a[1,1]+a[2,2]+a[3,3]+a[4,4]
Fc(v::Vector{T}) where T = F9(T, mats(v)...)
"relaxed problem: v = x, w1, w2, w3, t1, t2, t3, c, D, w', w''"
Fr(v::Vector{T}) where T = F9(T, mats(v[1:4], T[one(T); v[5:7]], v[8:11])...)
function F9(::Type{T}, j, m, or) where T
    j = 10*j; j2 = j*j; j3 = j2*j; r(a, b) = transpose(a)*b; r1 = vec(r(or, j)); r2 = vec(r(r1, j)); r3 = vec(r(r2, j)); a = r3[1]; m2 = vec(r(r2, m)); m3 = vec(r(r3, m)); dt(a, b) = sum(a[i]*b[i] for i in 1:4)
    T[tr_(j), tr_(j2), tr_(j3), sum(j2[i,k]*j2[k,i] for i in 1:4, k in 1:4), dt(m2, j2[:,1])/a, dt(m2, j3[:,1])/a, dt(m3, j[:,1])/a, dt(m3, j2[:,1])/a, dt(m3, j3[:,1])/a]
end
struct Tg; end
"value and holomorphic Jacobian"
function FJ(v::Vector{ComplexF64})
    n = length(v); Du = ForwardDiff.Dual{Tg,Float64,9}; P(f) = ForwardDiff.Partials(ntuple(f, 9)); w = [Complex(Du(real(v[i]), P(k->k == i ? 1. : 0.)), Du(imag(v[i]), P(k->0.))) for i in 1:n]; f = Fc(w)
    [vv(a) for a in f], [complex(ForwardDiff.partials(real(f[i]), k), ForwardDiff.partials(imag(f[i]), k)) for i in 1:n, k in 1:n]
end
"track F(v) = (1-s) p"
function track(v; hmin=1e-7, smax=400)
    p, M = FJ(v); s = 0.; h = .02; sc = max.(abs.(p), 1e-3)
    for it in 1:smax
        any(x->!isfinite(x), M) && return v, s, Inf; w = max.(.1, abs.(v)); dv = (M./sc)\(-p./sc); hh = min(h, 1-s); m = maximum(abs.(dv)./w); hh = min(hh, .3/m); hh < hmin*(1-s) && return v, s, Inf
        u = v+hh*dv; s1 = s+hh; ok = false; f = p; N = M
        for q in 1:4; f, N = FJ(u); any(x->!isfinite(x), N) && break; d = (N./sc)\((-f+(1-s1)*p)./sc); e = maximum(abs.(d)./w); e > .05 && q > 1 && break; e > .3 && break; u = u+d; if e < (s1 == 1 ? 1e-11 : 1e-5); ok = true; break; end; end
        if ok; v = u; s = s1; f, M = FJ(v); h = 1.7hh; maximum(abs.(v)) > 1e4 && return v, s, Inf; s == 1 && return v, s, norm(f); else; h = hh/3; end
    end
    v, s, Inf
end
startC(rng) = (g() = randn(rng)+im*randn(rng); r(a, b) = a+(b-a)*rand(rng); ComplexF64[r(.1,1.3)+.4im*randn(rng), r(-.5,2.5)+.5im*randn(rng), r(-.5,2)+.5im*randn(rng), r(-.5,2.5)+.5im*randn(rng), r(0,1.2)+.4im*randn(rng), r(.1,1.2)+.3im*randn(rng), 1.5g(), r(-.3,1.5)+.4im*randn(rng), r(-.3,1.5)+.4im*randn(rng)])
if abspath(PROGRAM_FILE) == @__FILE__
    BLAS.set_num_threads(1); seed, Tm, out = parse(Int, ARGS[1]), parse(Float64, ARGS[2]), ARGS[3]; isfile(out) && error("exists"); rng = MersenneTwister(seed); t0 = time(); n = ok = re = 0; io = open(out, "w"); S = Vector{ComplexF64}[]
    while time()-t0 < Tm
        global n, ok, re; n += 1; v, s, r = try track(startC(rng)) catch e; (e isa Sing || e isa SingularException) ? (zeros(ComplexF64,9), 0., Inf) : rethrow() end
        r < 1e-6 || continue; ok += 1; new = !any(maximum(abs.(v-u)) < 1e-5 for u in S); push!(S, v); im_ = maximum(abs.(imag.(v))); im_ < 1e-7 && (re += 1)
        println(io, new ? 1 : 0, " ", im_ < 1e-7 ? 1 : 0, " ", join([string(real(a), " ", imag(a)) for a in v], " ")); flush(io); (ok <= 12 || im_ < 1e-7) && (println(n, " ", round(time()-t0), " res ", round(r, sigdigits=2), new ? " new " : " old ", im_ < 1e-7 ? "REAL " : "", round.(im_ < 1e-7 ? real.(v) : v, digits=4)); flush(stdout))
    end
    println("paths ", n, " solutions ", ok, " different ", length(S) == 0 ? 0 : count(i->!any(maximum(abs.(S[i]-S[k])) < 1e-5 for k in 1:i-1), eachindex(S)), " real ", re)
end
