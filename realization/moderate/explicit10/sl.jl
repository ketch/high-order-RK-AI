# Semi-lifted equations for all words that end with t (NOTES.md, Section 3): chain and free levels as in redq.jl (functions chain, lower); the functionals of the top stages, the flag of U(e-1) and all nodes of the top level are unknowns
# U(e-1) after the top triple: Jphi, Jchi (F = <phi, chi>, W_(m-2)(J chi) = 0) and H, with a flag H_2 < H_3 < ..; W_k (k <= m-4) acts on H_(k+1)
include("redq.jl"); include("dd.jl")
struct SL{T}; q::RK{T}; b::Int; end                               # b = dim S
bdim(q::RK) = q.m+2
SL(T, op, w, K, mk) = (w[end] == 't' || error("word"); q = RK(T, op, w, K, mk); SL{T}(q, bdim(q)))
"unknowns: chain, free levels, top: rho, k, y_(m-2)..y_2, theta (2), n (2m), W' (2m-2), W_(m-2) .. W_2, X (b x (m-3))"
function blocks(s::SL); q = s.q; ic, il, _ = parts(q); m = q.m; nt = 2+(m-3)+2+2m+2m-2+sum(2k for k in 2:m-2)+s.b*(m-3); n0 = length(ic); n1 = length(il); (1:n0, n0+1:n0+n1, n0+n1+1:n0+n1+nt); end
dn2(s) = sqrt((1/(s^2+1e-12)+1)/2)
function start(s::SL, rng); q = s.q; v = start(q, rng); ic, il, _ = parts(q); B = blocks(s); m = q.m; nt = length(B[3]); [v[ic]; v[il]; -.2 .+ 1.5rand(rng); .5randn(rng); -.2 .+ 1.5rand(rng, m-3); .4 .* randn(rng, nt-2-(m-3))]; end
function topL(s::SL{T}, C, Z, v::Vector{S}; detail=false) where {T,S}
    q = s.q; c = q.p.c; m = q.m; b = s.b; D = q.e+1; TM, JM = mats(c, D); i = Ref(0); nx(k) = (a = v[i[]+1:i[]+k]; i[] += k; a); rho, kk = nx(2); ys = nx(m-3); th = unit(nx(2)); nn = unit(nx(2m)); w1 = unit(nx(2m-2)); ws = [unit(nx(2k)) for k in m-2:-1:2]; X = gs(reshape(nx(b*(m-3)), b, m-3)); Q = C.Q; r = S[]
    N = mmu(Q, nn); W1 = mmu(Q[:, 1:2m-2], w1); Sb = hcat(Z.JFb, Z.R); H = mmu(Sb, X); sH = TM*H; JH = JM*H; app(x, d) = append!(r, x .* d)
    Cc = cpl(hcat([i == j ? one(S) : zero(S) for i in 1:b, j in 1:2], X), nothing, b-2-(m-3)); sS = hcat(TM*Z.JFb, Z.sR); sn = mmu(sS, Cc); rn = mmu(Sb, Cc); a = tmu(rn, N); bb = tmu(rn, W1); s4 = nv(bb); sn1 = nv(a); sn2 = nv(nn[2m-1:2m]); d4 = dn2(s4); dN = dn2(sn1)*dn2(sn2)
    app(tmu(Z.JY, W1), d4); app(tmu(H, W1), d4); app(tmu(sH, W1), d4); app(tmu(Z.JY, N), dN); app(tmu(H, N), dN); app(tmu(sH, N), dN); app(tmu(sn, N) .- rho .* a .- kk .* bb, dN); sz = [s4, sn1, sn2]
    Jc = unit(JM*mmu(Z.F, th)); Jp = unit(JM*mmu(Z.F, [-th[2], th[1]]))
    for (j, k) in enumerate(m-2:-1:2)
        W = mmu(Q[:, 1:2k], ws[j]); y = ys[j]; if j == 1; p = Jp; elseif j == 2; p = Jc; else; p = H[:, k+1]; end; sk = dot(W, p); d = dn2(sk); push!(sz, sk); sp = TM*p; app([dot(W, JM*p), dot(W, sp)-y*sk], d); j == 1 && app([dot(W, Jc), dot(W, TM*Jc), dot(W, JM*Jc)], d); l = j <= 2 ? (1:m-3) : (1:k); app(tmu(H[:, l], W), d); app(tmu(sH[:, l], W), d); app(tmu(JH[:, l], W), d)
    end
    P1 = C.P1; P2 = unit(JM'*P1); P1s = TM'*P1; P1s = unit(P1s .- dot(P1s, P1) .* P1); H2 = H[:, 1:2]; append!(r, tmu(H2, P2)); k1 = tmu(H2, P1); k2 = tmu(H2, P1s); push!(r, (k1[1]*k2[2]-k1[2]*k2[1])/sqrt(sum(abs2, k1)+sum(abs2, k2)))
    detail ? (r=r, rho=rho, ys=ys, N=N, W1=W1, kk=kk, sizes=[sz; kk]) : r
end
eqs(s::SL, v::Vector) = (B = blocks(s); C = chain(s.q, v[B[1]]); Z = lower(s.q, v[B[2]]); [C.r; topL(s, C, Z, v[B[3]])])
struct SF{T}; s::SL{T}; end
(f::SF)(v) = eqs(f.s, v)
function jaco(f::SF{T}, v::Vector{Float64}) where T
    s = f.s; q = s.q; B = blocks(s); on = 1.0; C0 = chain(q, v[B[1]]); Z0 = lower(q, v[B[2]]); D = ForwardDiff.Dual{JTag,Float64,CH}; nc = length(C0.r); r0 = topL(s, C0, Z0, v[B[3]]); M = zeros(nc+length(r0), length(v)); rest = collect(B[3]); vt = v[B[3]]; o3 = first(B[3])-1
    seed(w, o, ss) = (u = [D(x) for x in w]; for (k, i) in enumerate(ss); 1 <= i-o <= length(w) && (u[i-o] = D(w[i-o], ForwardDiff.Partials(ntuple(j -> j == k ? on : 0.0, CH)))); end; u)
    for kind in 1:2, g in [B[kind][i:min(end, i+CH-1)] for i in 1:CH:length(B[kind])]
        ss = collect(g); while length(ss) < CH && !isempty(rest); push!(ss, popfirst!(rest)); end; w = seed(v[B[kind]], first(B[kind])-1, ss); C = kind == 1 ? chain(q, w) : C0; Z = kind == 2 ? lower(q, w) : Z0; r = topL(s, C, Z, seed(vt, o3, ss))
        for (k, i) in enumerate(ss); kind == 1 && for j in 1:nc; M[j, i] = ForwardDiff.partials(C.r[j], k); end; for j in eachindex(r); M[nc+j, i] = ForwardDiff.partials(r[j], k); end; end
    end
    while !isempty(rest); ss = splice!(rest, 1:min(CH, length(rest))); r = topL(s, C0, Z0, seed(vt, o3, ss)); for (k, i) in enumerate(ss), j in eachindex(r); M[nc+j, i] = ForwardDiff.partials(r[j], k); end; end
    M
end
"unknowns of redq.jl at a zero"
function tored(s::SL{T}, v::Vector{Float64}) where T
    q = s.q; B = blocks(s); m = q.m; C = chain(q, v[B[1]]); Z = lower(q, v[B[2]]); D = topL(s, C, Z, v[B[3]]; detail=true); Ws = kr(C.Q[:, 1:2m-2], Z.JY, q.E); h1 = tmu(Ws, D.W1); w = mmu(Ws, unit(h1)); o = tmu(Z.R, w); s1 = nv(o); h2 = Float64[]
    if top2(q); a = tmu(Z.A, D.N); c1 = D.kk*s1*nv(h1); h2 = unit(tmu(cpl(collect(hcat(collect((Z.AsR .- D.rho .* Z.AR)'), -(o ./ s1))'), q.E, 2), [a; c1])); end
    u = zeros(length(start(q, MersenneTwister(1)))); ic, il, it = parts(q); u[ic] = v[B[1]]; u[il] = v[B[2]]; u[it] = [unit(h1); h2; D.rho; D.ys]; u
end
