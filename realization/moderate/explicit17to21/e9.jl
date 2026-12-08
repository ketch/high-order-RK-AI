# e = 9 with 21 stages before the chain: I alpha, stages of orders 7, 7, 8, 8, 8, 9, 9, 9, 9, 9, w = 4.    NOTES.md, Section 5.
# Orders 20 (K = 8, 48 stages), 21 (K = 9, 53; marks free), 22 (K = 10, 57).   Variable q = d s in [0,1]; all nodes here are multiplied by d; J = integral in q.
# om = J v0, u = J om. f_k = psi p_k, g_k = psi p_k J; F0 = f_0, F1 = g_1, F_i = g_i + sum_{0<k<i} z_ik f_k (i = 2, 3, 4); U(9) before the chain = common kernel of F0..F4 in q P_8 (dimension 4).
# It contains e1 = J^2 u, e2 = (q-X) J u, e4 = J b - ka J u and (Q u - th J u - sig b), (q-y4) b - ka' J u, with Q quadratic, b = q + ... (if b had no linear term, a stage of order 9 would have the node 0).
# Elimination: x_2..x_5 as in e8r.jl (with om instead of v0); X, z21, z32, z31 from e1, e2; F4 = G0 + zeta G1; e4 = q^2/2 + O(q^3) is the unique element of this form modulo e1, e2; b* = e4', b = b* + ka u + al q u.
# Two equations are left for D, d, a, x_1, zeta, (x_6):  F(q^2 u), F(q u), F(u), F(J u), F(b*) are dependent, and F(q b*) is in their span (F = (F0..F4)). Then a cubic equation gives y4, ka, al.
#   julia e9.jl K seed seconds out.jsonl [dmin dmax]
include("e8r.jl")
const DG = 10                                   # polynomials: coefficients of q^0..q^DG
pv(b, S=eltype(b)) = S[i <= length(b) ? b[i] : zero(b[1]) for i in 1:DG+1]
vq(D, d) = (E = -12*(D+1); z = zero(D); [z, one(D), z, E/(6d^2), -E/(6d^3), E/(20d^4)])
"chain nodes: returns x_1..x_I (times d) or nothing"
function chain9(D::S, d::S, a::S, x1::S, fr, mk::Vector{T}, sgn, pm) where {S,T}
    gx, gw = gauss(T, 14); b1 = Jn(vq(D, d), 4); j1 = Jp(b1); M = zeros(S, 5); N = zeros(S, 6)
    for i in 1:14; y = gx[i]; z = 2y-1; w = gw[i]*(1-y)*(1-y-a)*prod(1-y-a*m for m in mk); for q in fr; w = w*(y-q); end; wm = w*evalpoly(y, j1); wn = w*evalpoly(y, b1); for k in 1:5; M[k] += wm; N[k] += wn; wm *= z; wn *= z; end; N[6] += wn; end
    dt = M[1]*M[3]-M[2]*M[2]; sol(r1, r2) = ((r1*M[3]-r2*M[2])/dt, (M[1]*r2-M[2]*r1)/dt); A = sol(-M[4], -M[5]); B = sol(-M[3], -M[4]); al = [N[k+3]+A[2]*N[k+1]+A[1]*N[k] for k in 1:3]; be = [N[k+2]+B[2]*N[k+1]+B[1]*N[k] for k in 1:3]
    q2 = be[2]^2-be[1]*be[3]; q1 = 2al[2]*be[2]-al[1]*be[3]-al[3]*be[1]; q0 = al[2]^2-al[1]*al[3]; dis = q1^2-4q2*q0; val(dis) > 0 || return nothing
    t = -2q0/(q1+sgn*sqrt(dis)); z = cub(S[A[1]+t*B[1], A[2]+t*B[2], t]); z === nothing && return nothing; S[x1; ((al[2]+t*be[2])/(al[1]+t*be[1])+1)/2; S[[(u+1)/2 for u in z]; fr][pm]]
end
const BQ = randn(MersenneTwister(5), 5, 2)
"two residuals and data; v = (D, d, a, x_1, zeta, free nodes)"
function eq9(v::Vector{S}, mk::Vector{T}, sgn, pm; detail=false) where {S,T}
    D, d, a, x1, zeta = v[1:5]; x = chain9(D, d, a, x1, v[6:end], mk, sgn, pm); x === nothing && return fill(S(NaN), 2); I = length(x); gx, gw = gauss(T, 14)
    f = zeros(S, DG+2, 5)                       # f[j+1, k+1] = psi(p_k q^j)
    for i in 1:14; y = gx[i]; q = S(gw[i]*(1-y))*(1-y-a)*prod(1-y-a*m for m in mk); for k in I:-1:0; k <= 4 && (t = q; for j in 0:DG+1; f[j+1, k+1] += t; t *= y; end); k > 0 && (q *= y-x[k]); end; end
    fv(k) = f[1:DG+1, k+1]; gv(k) = S[f[j+2, k+1]/(j+1) for j in 0:DG]; z = zero(S); om = Jp(vq(D, d)); u = Jp(om); ju = Jp(u); e1 = pv(Jp(ju)); sju = pv(mulx(ju, z)); uu = pv(u); jv = pv(ju); su = pv(mulx(u, z)); s2 = pv(mulx(mulx(u, z), z)); nrm(F) = F ./ sqrt(sum(abs2, F[2:10]))
    X = dot(fv(0), sju)/dot(fv(0), jv); e2 = sju-X*jv; F2 = gv(2)-(dot(gv(2), e2)/dot(fv(1), e2))*fv(1); z32 = -dot(gv(3), e1)/dot(fv(2), e1); F3 = gv(3)+z32*fv(2); F3 -= (dot(F3, e2)/dot(fv(1), e2))*fv(1)
    clr(F) = (G = F-(dot(F, e1)/dot(fv(2), e1))*fv(2); nrm(G-(dot(G, e2)/dot(fv(1), e2))*fv(1))); G0 = clr(gv(4)); G1 = clr(fv(3)); Fm = hcat(nrm(fv(0)), nrm(gv(1)), nrm(F2), nrm(F3), nrm(G0+zeta*G1))
    # e4 = q^2/2 + h_3 q^3 + ... + h_9 q^9 with two more conditions (orthogonal to e1, e2 in the coefficients) that fix it modulo e1, e2
    A = vcat(Fm'[:, 4:10], reshape(e1[4:10], 1, 7), reshape(e2[4:10], 1, 7)); h = A \ S[-Fm[3, 1]/2, -Fm[3, 2]/2, -Fm[3, 3]/2, -Fm[3, 4]/2, -Fm[3, 5]/2, z, z]; e4 = S[0; 0; T(1)/2; h; 0]; b = S[j <= DG ? j*e4[j+1] : z for j in 1:DG+1]; sb = pv(mulx(b, z)[1:DG+1])
    B5 = hcat(s2, su, uu, jv, b); A5 = Fm'*B5; cs = S[sqrt(sum(abs2, A5[:, j])) for j in 1:5]; A5 = A5 ./ cs'; t = Fm'*sb; nt = sqrt(sum(abs2, t)); l = hcat(vcat(A5', T.(BQ[:, 1])'), S[T.(BQ[:, 2]); z]) \ S[z, z, z, z, z, one(S)]; w = l[1:5]; dl = 1+1/(D+1)^2
    r = S[l[6]/sqrt(sum(abs2, w))*dl, dot(w, t)/(nt*sqrt(sum(abs2, w)))*dl]; detail || return r
    (r=r, D=D, d=d, a=a, x=x, X=X, b=b, e=(e1, e2, e4), om=om, u=u, ju=ju, Fm=Fm, B5=B5, sb=sb, smin=val(1/sum(abs, h)))
end
"y4, ka, al, Q: from the null vector n of F(B5) and one representation c of F(q b*); all real solutions (T = element type)"
function finish(E)
    T = eltype(E.b); A5 = E.Fm'*E.B5; cs = [sqrt(sum(abs2, A5[:, j])) for j in 1:5]; A = A5 ./ cs'; t = E.Fm'*E.sb; best = (zero(T), 0); for j in 1:5; m = abs(det((A[:, setdiff(1:5, j)]'*A[:, setdiff(1:5, j)]))); m > best[1] && (best = (m, j)); end; j = best[2]; j == 0 && return []; o = setdiff(1:5, j); ls(y) = (M = A[:, o]; qr(M) \ y)
    n = zeros(T, 5); n[j] = 1; n[o] = -ls(A[:, j]); c = zeros(T, 5); c[o] = ls(t); n ./= cs; c ./= cs
    # q b - y4 b - ka' J u in U, b = b* + ka u + al q u:  al = -c1, y4 = c5, ka = y4 al - c2, y4 ka = c3, with c -> c + tau n
    g(ta) = (q = c+ta*n; al = -q[1]; y4 = q[5]; ka = y4*al-q[2]; (y4*ka-q[3], y4, ka, al)); p0 = g(zero(T))[1]; ys = [g(T(k))[1] for k in 1:3]      # cubic polynomial in tau: coefficients by interpolation after scaling
    L = maximum(abs, c)/maximum(abs, n); V = [T(k)^i for k in (-1, 0, 1, 2), i in 0:3]; co = V \ [g(T(k)*L)[1] for k in (-1, 0, 1, 2)]; rts = T[]
    cf = Complex{Float64}.(Float64.(co ./ maximum(abs, co))); C = abs(cf[4]) < 1e-13 ? Float64[] : real.(filter(z -> abs(imag(z)) < 1e-9*(1+abs(z)), eigvals([0 0 -cf[1]/cf[4]; 1 0 -cf[2]/cf[4]; 0 1 -cf[3]/cf[4]]))); sol = []
    for z0 in C; z = T(z0); for it in 1:(T == Float64 ? 3 : 12); z -= evalpoly(z, co)/evalpoly(z, [co[2], 2co[3], 3co[4]]); end; _, y4, ka, al = g(z*L); sg = -n[5]; Q = [n[3]+sg*ka, n[2]+sg*al, n[1]]; push!(sol, (y4=y4, ka=ka, al=al, Q=Q, sig=sg, b=E.b+ka*pv(E.u)+al*pv(mulx(E.u, zero(T))))); end
    sol
end
"zeros of Q, or nothing"
quad(Q) = (t = Q[2]^2-4Q[1]*Q[3]; t > 0 ? (r = sqrt(t); [(-Q[2]-r)/(2Q[3]), (-Q[2]+r)/(2Q[3])]) : nothing)
function main9()
    K, sd = parse.(Int, ARGS[1:2]); lim = parse(Float64, ARGS[3]); out = ARGS[4]; dr = length(ARGS) > 5 ? parse.(Float64, ARGS[5:6]) : [.3, 1.5]; BLAS.set_num_threads(1); rng = MersenneTwister(sd); NI = Dict(8=>5, 9=>6, 10=>6, 11=>7)[K]; P = perms(NI-2); t0 = time(); cnt = Dict{String,Int}(); nt = n = ok = 0; add(s) = (cnt[s] = get(cnt, s, 0)+1); best = fill(Inf, 8)
    rep() = (@printf("%d samples, %d starts, good %d, %s, best %s, %.0f s\n", nt, n, ok, join(["$k $(cnt[k])" for k in sort(collect(keys(cnt)))], ", "), join([@sprintf("%.0e", b) for b in sort(best)], " "), time()-t0); flush(stdout)); nxt = 30.0
    while time()-t0 < lim
        time()-t0 > nxt && (rep(); nxt += max(30.0, lim/20)); mk = MKS(K, rng); mindist([0; 1; mk]) < .05 && continue
        v0 = [-4+8rand(rng); dr[1]+(dr[2]-dr[1])*rand(rng); .3+1.0rand(rng); -.2+1.4rand(rng); tan(1.4*(2rand(rng)-1)); -.2 .+ 1.4rand(rng, NI-5)]; sg = rand(rng, (-1, 1)); pm = rand(rng, P); nt += 1; chain9(v0[1], v0[2], v0[3], v0[4], v0[6:end], mk, sg, pm) === nothing && continue
        n += 1; f(v) = eq9(v, mk, sg, pm); v, r = lm(f, v0; it=150, pat=10); r < maximum(best) && (best[argmax(best)] = r); if !(r < 1e-10); add("no zero"); continue; end
        E = eq9(v, mk, sg, pm; detail=true); Jm = try ForwardDiff.jacobian(f, v) catch; [NaN;;] end; all(isfinite, Jm) || (add("Jacobian"); continue); sv = svdvals(Jm); mks = [1.0; 1 .- E.a .* [1; mk]]; sep = min(mindist([0.0; E.x]), minimum(abs(x-m) for x in E.x for m in mks))
        s = maximum(abs, E.x) > 3 ? "node far away" : abs(v[2]) > 4 || abs(v[2]) < .1 ? "d" : abs(v[1]+1) < 1e-2 ? "D=-1" : abs(v[1]) < 1e-3 ? "D=0" : !(sv[2] > 1e-8*sv[1]) ? "singular" : sep < 1e-3 ? "nodes equal" : mindist([0.0; v[3]; v[3] .* mk]) < 1e-2 ? "marks" : ""; ss = nothing
        if s == ""; so = finish(E); s = isempty(so) ? "no y4" : "complex Q"; for q in so; qz = quad(q.Q); qz === nothing && continue; N = [0.0; E.x; E.X; q.y4; qz]; m = mindist(N); t = m < 1e-4 ? "stage nodes equal" : maximum(abs, N) > 8 ? "stage node far away" : "good"; (s == "good" && ss[1] >= m) && continue; (t == "good" || s != "good") && (s = t; ss = (min(m, sep), q, qz)); end; end
        add(s); good = s == "good"; ok += good; (good ? ok <= 60 : cnt[s] <= 3) && (@printf("%s r %.0e sv %.0e %.0e D %.4f d %.4f a %.4f x %s X %.4f small %.0e %s\n", uppercase(s), r, sv[1], sv[2], v[1], v[2], v[3], round.(E.x, digits=4), E.X, E.smin, ss === nothing ? "" : @sprintf("y4 %.4f Q %s sep %.1e", ss[2].y4, string(round.(ss[3], digits=4)), ss[1])); flush(stdout))
        good && open(h -> println(h, "{\"K\":$K,\"mk\":[$(join(mk, ","))],\"v\":[$(join(v, ","))],\"sgn\":$sg,\"pm\":[$(join(pm, ","))],\"y4\":$(ss[2].y4),\"sep\":$(ss[1]),\"sv\":$(sv[2])}"), out, "a")
    end
    print("end: "); rep()
end
if abspath(PROGRAM_FILE) == joinpath(@__DIR__, "e9.jl"); main9(); end
