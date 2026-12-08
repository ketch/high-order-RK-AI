# Order 20 with 47 stages: K = 8 first part from a seed of order 9 (13 stages): endpoint, S6 (order 6), S7 (order 7, node s), T (order 8, node s), H1, H2 (order 8), marks x1, x2, x3 (order 9): 22 stages. Joined with the second part of n9.jl.   NOTES.md, Section 6.
# First part, linear equations: unknowns s, phi (q in U(6) = <w1, w2>), x1, x2, x3, h1, h2, h3; 6 equations.   T kills (t-s) U(7) and J^2 q; U7' = kernel of T J in U(7).
#   julia j8.jl seed seconds out.jsonl [opening 0..6]
include("n9.jl")
const N10 = 10
"basis (columns: coefficients of t^0..t^9) of the polynomials of degree <= n killed by E_0, E_1 and the moments 0..k-1, orthonormal on [0,1]"
function ubasis(T, n, k)
    gx, gw = gauss(T, 14); cols = Vector{T}[]; cons = [T(1)*x^i for x in gx, i in 0:k-1]
    # t(1-t) p, p of degree <= n-2, orthogonal to t^i: Gram-Schmidt on values at the Gauss nodes
    P = [(c = zeros(T, N10); c[j+2] = 1; c[j+3] = -1; c) for j in 0:n-2]; ip(a, b) = sum(gw[i]*a[i]*b[i] for i in 1:14); va(c) = [evalpoly(x, c) for x in gx]
    G = T[ip(cons[:, i], va(p)) for i in 1:k, p in P]; R = copy(G); pv = Int[]; for r in 1:k; j = argmax([q in pv ? T(-1) : abs(R[r, q]) for q in 1:length(P)]); push!(pv, j); R[r, :] ./= R[r, j]; for q in 1:k; q == r || (R[q, :] .-= R[q, j] .* R[r, :]); end; end
    for j in 1:length(P); j in pv && continue; c = copy(P[j]); for r in 1:k; c .-= R[r, j] .* P[pv[r]]; end; for it in 1:2, q in cols; c .-= ip(va(c), va(q)) .* q; end; push!(cols, c ./ sqrt(ip(va(c), va(c)))); end; reduce(hcat, cols)
end
const UB = Dict{Any,Any}()
ub(T) = get!(UB, (T, T == BigFloat ? precision(BigFloat) : 0)) do; (ubasis(T, 6, 3), ubasis(T, 7, 2), ubasis(T, 8, 1)); end
Jc(c) = (S = eltype(c); S[zero(S); [c[i]/i for i in 1:length(c)]]); tc(c, s) = (S = promote_type(eltype(c), typeof(s)); S[(i > 1 ? c[i-1] : zero(S))-(i <= length(c) ? s*c[i] : zero(S)) for i in 1:length(c)+1])
const RB = randn(MersenneTwister(11), 8, 8)
"coordinates of g (in U(8)) in the orthonormal basis"
function crd(g, ::Type{T}) where T; gx, gw = gauss(T, 14); U8 = ub(T)[3]; [sum(gw[i]*evalpoly(gx[i], g)*evalpoly(gx[i], U8[:, j]) for i in 1:14) for j in 1:6]; end
function fpart(p::Vector{S}, ::Type{T}; detail=false) where {S,T}
    s, ph, x1, x2, x3, h1, h2, h3 = p; W6, U7, U8 = ub(T); q = cos(ph) .* W6[:, 1] .+ sin(ph) .* W6[:, 2]; nn(v) = v ./ sqrt(sum(abs2, v)); cd(g) = S.(crd(S.(g), T))
    A = Matrix(reduce(hcat, [cd(tc(U7[:, 1], s)), cd(tc(U7[:, 2], s)), cd(tc(U7[:, 3], s)), cd(tc(U7[:, 4], s)), nn(cd(Jc(Jc(q)))), S.(T.(RB[1:6, 1]))])'); Tv = nn(A \ S[0, 0, 0, 0, 0, 1])
    E(x) = S[evalpoly(x, U8[:, j]) for j in 1:6]; I(x) = S[evalpoly(x, Jc(U8[:, j])) for j in 1:6]; M = Matrix(hcat(I(x1), I(x2)+h1*E(x1), I(x3)+h2*E(x1)+h3*E(x2))'); m1 = nn(M[1, :]); m2 = M[2, :]; m2 = nn(m2-dot(m2, m1)*m1); m3 = M[3, :]-dot(M[3, :], m1)*m1; m3 = nn(m3-dot(m3, m2)*m2); Q = Matrix(hcat(m1, m2, m3)')
    ta = Q*Tv; r = Tv-Q'*ta; TJ = S[dot(Tv, cd(Jc(U7[:, j]))) for j in 1:4]; T0 = S[dot(Tv, cd(U7[:, j])) for j in 1:4]; B = Matrix(hcat(nn(TJ), nn(T0), S.(T.(RB[1:4, 2])), S.(T.(RB[1:4, 3])))'); F = B \ S[0 0; 0 0; 1 0; 0 1]; f = [nn(U7*F[:, 1]), nn(U7*F[:, 2])]
    # three values -> two: complement of ta
    e = S.(T.(RB[1:3, 4])); n1 = nn(e-dot(e, ta)/dot(ta, ta)*ta); t1 = nn(ta); n2 = S[t1[2]*n1[3]-t1[3]*n1[2], t1[3]*n1[1]-t1[1]*n1[3], t1[1]*n1[2]-t1[2]*n1[1]]; Q2 = Matrix(hcat(n1, n2)')*Q
    A0 = hcat([Q2*cd(g) for g in f]...); AJ = hcat([Q2*cd(Jc(g)) for g in f]...); At = hcat([Q2*cd(tc(g, zero(S))) for g in f]...); dt = A0[1, 1]*A0[2, 2]-A0[1, 2]*A0[2, 1]; Ai = S[A0[2, 2] -A0[1, 2]; -A0[2, 1] A0[1, 1]] ./ dt; j = Ai*AJ; m = Ai*At; nj = sqrt(sum(abs2, j)); nm = one(S)
    res = S[r; (j[1, 1]+j[2, 2])/nj; 2*(j[1, 1]*j[2, 2]-j[1, 2]*j[2, 1])/nj^2; tr(j*m)/(nj*nm)]; detail || return res
    (r=res, T=Tv, Q=Q, f=f, F=F, j=j, m=m, q=q, M=M, U7=U7, U8=U8, TJ=TJ)
end
split8(v) = (v[1:8], v[9:end])
"joint residual: v = (first part: 8 | d, zeta, a, chain 5)"
function joint(v::Vector{S}, O, ::Type{T}) where {S,T}; p = v[1:8]; d, ze, a = v[9:11]; S[fpart(p, T); eqn(S[d; ze; a; a*p[3]; a*p[4]; a*p[5]; v[12:16]], 9, T[], O)]; end
"singular values of f_1..f_4 on U(9): the chain needs rank 4"
function chainrank(E, I=length(E.x)); gx, gw = gauss(Float64, 14); M = zeros(4, 4); B = [Float64.(e) for e in E.e]; for k in 1:4, j in 1:4; M[k, j] = sum(gw[i]*(1-gx[i])*(1-gx[i]-E.a)*prod(1-gx[i]-t for t in E.m)*prod(gx[i]-E.x[u] for u in k+1:I; init=1.0)*evalpoly(gx[i], B[j]) for i in 1:14); end; for j in 1:4; M[:, j] ./= norm(M[:, j]); end; for k in 1:4; M[k, :] ./= norm(M[k, :]); end; svdvals(M); end
function nodes1(D); e = eigen(Float64.(D.m)); j = Float64.(D.j); F = svd(j); k = F.V[:, 2]; mk = Float64.(D.m)*k; y2 = dot(k, mk); y1 = tr(Float64.(D.m))-y2; (y1, y2); end
function mainj()
    sd = parse(Int, ARGS[1]); lim = parse(Float64, ARGS[2]); out = ARGS[3]; opn = length(ARGS) > 3 ? parse(Int, ARGS[4]) : 5; BLAS.set_num_threads(1); rng = MersenneTwister(sd); t0 = time(); OD = [opdata(Float64, i) for i in 1:length(OP)]; pool = Vector{Float64}[]; n1 = n2 = ok = 0; nxt = 60.0; best = fill(Inf, 6); cnt = Dict{String,Int}(); add(s) = (cnt[s] = get(cnt, s, 0)+1)
    rep() = (@printf("first: %d starts, %d zeros; joint: %d starts, good %d, %s, best %s, %.0f s\n", n1, length(pool), n2, ok, join(["$k $(cnt[k])" for k in sort(collect(keys(cnt)))], ", "), join([@sprintf("%.0e", b) for b in sort(best)], " "), time()-t0); flush(stdout))
    while time()-t0 < lim
        time()-t0 > nxt && (rep(); nxt += max(60.0, lim/20))
        if length(pool) < 300 && time()-t0 < max(60.0, .15lim)
            n1 += 1; p0 = [rand(rng); pi*rand(rng); .02 .+ .96rand(rng, 3); randn(rng, 3) .* .3]; p, r = lm(p -> fpart(p, Float64), p0; it=200, pat=12); r < 1e-10 || continue; D = fpart(p, Float64; detail=true); y = nodes1(D); Jm = svdvals(ForwardDiff.jacobian(p -> fpart(p, Float64), p)); x = p[3:5]
            okk = mindist([0; 1; x]) > .02 && maximum(abs, x .- .5) < 1.2 && Jm[6] > 1e-7*Jm[1] && mindist([0.0; 1; p[1]; y[1]; y[2]]) > 1e-3 && maximum(abs, [p; y...]) < 8 && Jm[6] > 1e-4; (length(pool) < 12 || !okk && n1 < 400) && @printf("%s s %.4f phi %.4f marks %s h %s nodes H %.4f %.4f sv %s\n", okk ? "FIRST" : "first, rejected:", p[1], p[2], round.(x, digits=4), round.(p[6:8], digits=3), y[1], y[2], join([@sprintf("%.0e", q) for q in Jm], " ")); flush(stdout); okk && push!(pool, p); continue
        end
        isempty(pool) && (println("no first part"); break); o = opn == 0 ? rand(rng, 1:length(OP)) : opn; O = OD[o]; p = rand(rng, pool); v0 = [p; .3+1.2rand(rng); tan(1.4*(2rand(rng)-1)); .3+1.0rand(rng); -.2 .+ 1.4rand(rng, 5)]; n2 += 1; G(v) = joint(v, O, Float64)
        v, r = lm(G, v0; it=200, pat=12); r < maximum(best) && (best[argmax(best)] = r); if !(r < 1e-9); add("no zero"); continue; end
        p, w = split8(v); x = p[3:5]; D = fpart(p, Float64; detail=true); y = nodes1(D); E = eqn([w[1:3]; w[3] .* x; w[4:end]], 9, Float64[], O; detail=true); sv = svdvals(ForwardDiff.jacobian(G, v)); M = [0.0; E.a; E.m]; rf = [1.0; 1 .- M[2:end]]; N = [0.0; E.x; E.X; E.y1; E.y2; E.y4]; cr = chainrank(E)
        s = mindist([0; 1; x]) < .01 ? "marks" : mindist([0.0; 1; p[1]; y[1]; y[2]]) < 1e-4 ? "first part nodes" : maximum(abs, [x; p[1]; y...]) > 4 ? "first part far" : maximum(abs, E.x) > 3 ? "chain far" : !(.1 < abs(E.d) < 4) ? "d" : !(sv[14] > 1e-9*sv[1]) ? "singular" : min(mindist([0.0; E.x]), minimum(abs(x-m) for x in E.x for m in rf)) < 1e-3 ? "nodes equal" : mindist(N) < 1e-4 ? "stage nodes equal" : maximum(abs, N) > 8 ? "stage far" : cr[4] < 1e-7 ? "chain rank" : "good"
        add(s); good = s == "good"; ok += good; (good || cnt[s] <= 3) && (@printf("%s op %d r %.0e marks %s s %.3f H %.3f %.3f d %.4f a %.4f x %s X %.4f y %.4f %.4f %.4f sv14 %.0e chain rank %.0e\n", uppercase(s), o, r, round.(x, digits=4), p[1], y[1], y[2], E.d, E.a, round.(E.x, digits=4), E.X, E.y1, E.y2, E.y4, sv[14], cr[4]); flush(stdout))
        good && open(h -> println(h, "{\"op\":$o,\"v\":[$(join(v, ","))]}"), out, "a")
    end
    print("end: "); rep()
end
if abspath(PROGRAM_FILE) == joinpath(@__DIR__, "j8.jl"); mainj(); end
