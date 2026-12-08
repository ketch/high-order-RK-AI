# e = 9 with 20 stages before the chain: openings of data/openings.txt (11 stages), stages of orders 7, 8, 8, 8 (fixed), then five stages of order 9 (nodes y1, y2, y1, y4, X), w = 4.   NOTES.md, Section 4.
# Orders 20 (K = 8, 47 stages), 21 (K = 9, 52; marks free), 22 (K = 10, 56).    Variable q = d s in [0,1]; nodes are multiplied by d; J = integral in q.
# u = J^2 v0, b = (q^2 - d P q + d^2 M) v0:   q b - 2 J b = L1 q u + d L0 u + L2 J u.   c = ka b + rh u + th q u + al J u + be J b: the element removed last; b1 = b - b1c u, b1c = L1 + d L0/y1.
# U(9) before the chain = <J c, (q-X) c, J^2 b1 - k1 c, J^2 u - k3 J b1 - k4 c>.   julia n9.jl K seed seconds out.jsonl [opening 1..6, 0 = all] [dmin dmax]
include("e8r.jl")
const OP = [split(l) for l in eachline(joinpath(@__DIR__, "data", "openings.txt"))]
opdata(T, i) = (p = T == Float64 ? parse.(Float64, OP[i][3:end]) : parse.(T, OP[i][3:end]); (v=p[1:5], P=p[6], M=p[7], L0=p[8], L1=p[9], L2=p[10]))
const DG = 11
const MODE = parse(Int, get(ENV, "MODE", "0"))          # 1: additional equation k2 = 0 (needed if y4 = X); 2: zeros with y4 = X are repelled
const RKJ = MODE == 1 ? 9 : 8
pv(b, S=eltype(b)) = S[i <= length(b) ? b[i] : zero(b[1]) for i in 1:DG+1]
const BC = randn(MersenneTwister(7), 5)
"v = (d, zeta, a, [marks], x_1..x_I); K = 9: three marks are unknowns; mk: marks divided by a (K = 8, 10)"
function eqn(v::Vector{S}, K, mk::Vector{T}, O; detail=false) where {S,T}
    d, zeta, a = v[1:3]; if K == 9; m = v[4:6]; x = v[7:end]; else; m = a .* mk; x = v[4:end]; end; I = length(x); gx, gw = gauss(T, 14); z = zero(S)
    f = zeros(S, DG+1, 5); for i in 1:14; y = gx[i]; q = S(gw[i]*(1-y))*(1-y-a); for t in m; q *= 1-y-t; end; for k in I:-1:0; k <= 4 && (t = q; for j in 0:DG; f[j+1, k+1] += t; t *= y; end); k > 0 && (q *= y-x[k]); end; end
    fv(k) = f[:, k+1]; gv(k) = S[[f[j+2, k+1]/(j+1) for j in 0:DG-1]; z]; f0, f1, f2 = fv(0), fv(1), fv(2)
    v0 = S[z; [O.v[j]/d^j for j in 1:5]]; u = Jp(Jp(v0)); b = padd(padd(mulx(mulx(v0, z), d*O.P), v0, d^2*O.M), z .* u, z); b = S[b; z]; qu = mulx(u, z); ju = Jp(u); jb = Jp(b)[1:9]; L0 = d*O.L0; L1 = S(O.L1); L2 = S(O.L2)
    B = [b, u, qu, ju, jb]; nb = [sqrt(sum(abs2, val.(w))) for w in B]; B = [B[i] ./ nb[i] for i in 1:5]
    A = S[dot(F, pv(h)) for (F, h) in ((F, n == 1 ? Jp(w) : Jp(Jp(w))) for (F, n) in ((f0, 1), (f1, 1), (f1, 2), (f2, 2)), w in B)]; for i in 1:4; A[i, :] ./= sqrt(sum(abs2, val.(A[i, :]))); end
    cc = vcat(A, S.(T.(BC))') \ S[z, z, z, z, one(S)]; cc = cc ./ sqrt(sum(abs2, cc)); c = pv(sum(cc[i] .* pv(B[i]) for i in 1:5)); ka, rh, th, al, be = [cc[i]/nb[i] for i in 1:5]
    j3(w) = pv(Jp(Jp(Jp(w)))); b1 = dot(f1, j3(b))/dot(f1, j3(u)); D = b1-L1                   # y1 = L0/D
    t1 = (th*L0, D*rh, D*ka*b1); r1 = sum(t1)/sqrt(sum(abs2, t1)); t2 = (2ka*b1*D, ka*L2*D, al*L0, be*b1*L0); r2 = sum(t2)/sqrt(sum(abs2, t2))
    qc = pv(mulx(c, z)[1:DG+1]); e1 = pv(Jp(c)[1:DG+1]); X = dot(f0, qc)/dot(f0, c); e2 = qc-X*c; nrm(F) = F ./ sqrt(sum(abs2, F[2:10])); h1 = dot(f1, e2)
    F2 = gv(2)-(dot(gv(2), e2)/h1)*f1; F3 = gv(3)-(dot(gv(3), e1)/dot(f2, e1))*f2; F3 -= (dot(F3, e2)/h1)*f1; clr(F) = (G = F-(dot(F, e1)/dot(f2, e1))*f2; nrm(G-(dot(G, e2)/h1)*f1)); Fm = hcat(nrm(f0), nrm(gv(1)), nrm(F2), nrm(F3), nrm(clr(gv(4))+zeta*clr(fv(3))))
    jju = pv(Jp(ju)); jb1 = pv(jb)-b1*pv(ju); jjb1 = pv(Jp(jb))-b1*jju; V(w) = Fm'*w; Fc, Fb, F3b, F3u = V(c), V(jb1), V(jjb1), V(jju)
    nn(w) = w ./ sqrt(sum(abs2, w)); c1 = nn(Fc); c2 = nn(Fb-dot(Fb, c1)*c1); R3 = F3b-dot(F3b, c1)*c1; R4 = F3u-dot(F3u, c1)*c1; R4 -= dot(R4, c2)*c2; r = S[r1; r2; R3 ./ sqrt(sum(abs2, F3b)); R4 ./ sqrt(sum(abs2, F3u))]; MODE == 0 && !detail && return r
    k1 = dot(F3b, Fc)/dot(Fc, Fc); G11, G12, G22 = dot(Fb, Fb), dot(Fb, Fc), dot(Fc, Fc); h3, h4 = dot(Fb, F3u), dot(Fc, F3u); dt = G11*G22-G12^2; k3 = (h3*G22-h4*G12)/dt; k4 = (G11*h4-G12*h3)/dt; y1 = L0/D; y2 = ka*L0/(th*y1)
    # (q-y4) J b1 - k2 c is in U(9)   (uses r1 = r2 = 0)
    Bc = (2b1+L2)*(1-y2/y1); Ac = 3+be*y2/ka; y4 = y2+Bc*k3; k2 = Ac*k1+Bc*k4; MODE == 1 && (r = S[r; k2/sqrt((Ac*k1)^2+(Bc*k4)^2+1e-30)]); MODE == 2 && (r = r .* sqrt(1+(T(0.05)/(y4-X))^2)); detail || return r
    (r=r, d=d, a=a, m=m, x=x, X=X, y1=y1, y2=y2, y4=y4, k1=k1, k2=k2, Ac=Ac, Bc=Bc, k3=k3, k4=k4, b1=b1, c=c, cc=(ka, rh, th, al, be), Fm=Fm, u=u, b=b, ju=ju, jb=jb, v0=v0, e=(e1, e2, jjb1-k1*c, jju-k3*jb1-k4*c))
end
function mainn()
    K, sd = parse.(Int, ARGS[1:2]); lim = parse(Float64, ARGS[3]); out = ARGS[4]; opn = length(ARGS) > 4 ? parse(Int, ARGS[5]) : 0; dr = length(ARGS) > 6 ? parse.(Float64, ARGS[6:7]) : [.3, 1.5]; BLAS.set_num_threads(1); rng = MersenneTwister(sd); NI = Dict(8=>5, 9=>6, 10=>6)[K]; RK = K == 8 ? 8 : 8
    t0 = time(); cnt = Dict{String,Int}(); n = ok = 0; add(s) = (cnt[s] = get(cnt, s, 0)+1); best = fill(Inf, 6); nxt = 30.0; OD = [opdata(Float64, i) for i in 1:length(OP)]
    rep() = (@printf("%d starts, good %d, %s, best %s, %.0f s\n", n, ok, join(["$k $(cnt[k])" for k in sort(collect(keys(cnt)))], ", "), join([@sprintf("%.0e", b) for b in sort(best)], " "), time()-t0); flush(stdout))
    while time()-t0 < lim
        time()-t0 > nxt && (rep(); nxt += max(30.0, lim/20)); o = opn == 0 ? rand(rng, 1:length(OP)) : opn; O = OD[o]; a0 = .3+1.0rand(rng); mk = K == 9 ? Float64[] : MKS(K, rng); ms = K == 9 ? a0 .* rand(rng, 3) : Float64[]
        v0 = [dr[1]+(dr[2]-dr[1])*rand(rng); tan(1.4*(2rand(rng)-1)); a0; ms; -.2 .+ 1.4rand(rng, NI)]; mindist([0; a0; ms; a0 .* mk]) < .04 && continue
        n += 1; F(v) = eqn(v, K, mk, O); v, r = lm(F, v0; it=200, pat=12); r < maximum(best) && (best[argmax(best)] = r); if !(r < 1e-9); add("no zero"); continue; end
        E = eqn(v, K, mk, O; detail=true); Jm = try ForwardDiff.jacobian(F, v) catch; [NaN;;] end; all(isfinite, Jm) || (add("Jacobian"); continue); sv = svdvals(Jm); M = [0.0; E.a; E.m]; rf = [1.0; 1 .- M[2:end]]; N0 = 0; sep = min(mindist([0.0; E.x]), minimum(abs(x-m) for x in E.x for m in rf)); N = [0.0; E.x; E.X; E.y1; E.y2; E.y4]
        s = maximum(abs, E.x) > 3 ? "chain node far away" : abs(E.d) > 4 || abs(E.d) < .1 ? "d" : mindist(M) < 1e-2 ? "marks equal" : maximum(abs, M) > 4 ? "mark far away" : !(length(sv) >= RKJ && sv[RKJ] > 1e-9*sv[1]) ? "singular" : sep < 1e-3 ? "nodes equal" : mindist(MODE == 1 ? N[1:end-1] : N) < 1e-4 ? "stage nodes equal" : maximum(abs, N) > 8 ? "stage node far away" : "good"
        add(s); good = s == "good"; ok += good; (good ? ok <= 60 : cnt[s] <= 3) && (@printf("%s op %d r %.0e sv %s d %.4f a %.4f m %s x %s X %.4f y %.4f %.4f %.4f k %.2e %.2e %.2e %.2e sep %.1e\n", uppercase(s), o, r, join([@sprintf("%.0e", q) for q in sv], " "), E.d, E.a, round.(E.m, digits=4), round.(E.x, digits=4), E.X, E.y1, E.y2, E.y4, E.k1, E.k2, E.k3, E.k4, min(sep, mindist(N))); flush(stdout))
        good && open(h -> println(h, "{\"K\":$K,\"op\":$o,\"mk\":[$(join(mk, ","))],\"v\":[$(join(v, ","))],\"sep\":$(min(sep, mindist(N))),\"sv\":$(sv[RKJ])}"), out, "a")
    end
    print("end: "); rep()
end
if abspath(PROGRAM_FILE) == joinpath(@__DIR__, "n9.jl"); mainn(); end
