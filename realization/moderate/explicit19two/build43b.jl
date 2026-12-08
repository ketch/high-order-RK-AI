# build43b.jl IN LINE OUT DIGITS SEED [lin]: explicit tableau with 43 stages, order 19, from a line "i1 i2 i5 k d x3 x4 x5 c D y2 y1 score" of find43b.jl.  NOTES.md, Sections 3 to 5.
# The tree equation sum b t^2 = 0 is solved for hidden parameters of the right end (option lin: random hidden parameters, not solved).
const OPT = copy(ARGS); const DIG = parse(Int, OPT[4]); const LIN = length(OPT) > 5
include("blib.jl"); include("leftA.jl"); include("leftS.jl"); include("halfS.jl"); include("find43b.jl")
const PF = ceil(Int, 3.33*(DIG+120)); setprecision(BigFloat, PF); Random.seed!(parse(Int, OPT[5])); mx(v) = Float64(maximum(abs.(v)))
q = split(readlines(OPT[1])[parse(Int, OPT[2])]); ii = round.(Int, parse.(Float64, q[1:3])); u = parse.(TB, q[4:11]); y1 = parse(TB, q[12]); u = refine(v->f4(v, ii), u, 4, DIG); d, c0 = u[2], u[6]
G = left5(u, ii); K = corea(u, G); e = eqs2(tabE(K), u[8]); println("equations ", mx(e.eq), " rest of l4 ", mx(e.res)); Xp = Xpr(K, y1); N = 12; pd(f) = pad(f, N)
# flag l1..l4 of La, l5, and the space M = kernel of the functionals of 22..26 in V_10
l1, l2v, l3, l4 = K.l1, K.ba+e.y2*K.bt, K.bg+e.h*K.bt, K.bt; phi(f) = BB(K.om, f, c0); r2(f) = Xp*phi(Jp(f))-phi(Jp(tm(f))); red(f) = pd(f)-r2(f)/r2(l1)*pd(l1)
V8 = [pd(tm(l1))-y1*pd(l1), pd(Jp(l1)), red(Jp(l2v)), red(pd(Jp(l3))-pd(l2v)), red(pd(Jp(l4))-e.a43*pd(l3)), red(pd(tm(l2v))-e.y2*pd(l2v)), red(pd(tm(l3))-e.y3*pd(l3)-e.h*pd(l2v)), red(pd(tm(l4))-e.y4*pd(l4)-e.e43*pd(l3)-pd(l2v))]
MB = [f/l2(f) for f in V8[1:5]]; let Q = svd(Float64.(reduce(hcat, [f/l2(f) for f in V8]))); println("M: singular values of the eight vectors (rank must be 5) ", round.(Q.S, sigdigits=2)); end
ta = let a = e.u; D = a[2]^2-4a[1]*a[3]; D > 0 || error("15', 16' not real"); TB[(-a[2]+sqrt(D))/2a[3], (-a[2]-sqrt(D))/2a[3]]; end
L5 = scl(quart5(G.L.x, G.L.s).p, d); W = (; V=MB, ta, Xp, y=TB[y1, e.y2, e.y3, e.y4], P=[l1, l2v, l3, l4])
x8 = sort([x for x in rroots((G.L.v0*ev(G.L.h, big(1.0))-G.L.h*ev(G.L.v0, big(1.0)))[2:end]) if abs(x-1) > 1e-6 && abs(x-u[1]) > 1e-6], by=x->abs(x-0.5))[1]; L = (; G.L..., x8); X = d*L.x; y5 = d*G.y5
println("x ", Float64.(X), " s ", Float64.(L.s), " y5 ", Float64(y5), " s6 ", Float64(G.s6), " y1..y4 ", Float64.(W.y), " X' ", Float64(Xp), " 15' 16' ", Float64.(ta), " c D ", Float64.(u[6:7]))
w1l, w2l = TB(0.35+0.2rand()), TB(1.1+0.3rand()); A1, c1 = halfS(L, d, w1l, w2l; quiet=true); nb5(p) = p/maximum(abs.(p)); cols = [pd(nb5(f)) for f in (l1, l2v, l3, l4, L5)]; mono(a) = [zeros(TB, a); one(TB)]
"least squares with a test of consistency"
function cons(A, B, tag, chk); n = size(A, 2); sc = [sqrt(sum(abs2, A[:,j])) for j in 1:n]; C = A./sc'; Z = (C'*C)\(C'*B); r = Float64(maximum(abs.(C*Z-B))/maximum(abs.(B))); push!(chk, tag=>r); r < 1e-40 || error(tag, " inconsistent: ", r); Z./sc; end
const PB = TB[pair(mono(a), f) for a in 0:8, f in MB]
"tableau for the hidden parameters h = r2, r3, x6, x8, x10, w', w'', th; t = live defect of degree 9"
function whole(h; say=false)
    RA, Wr, fu, yr, inf = redirect_stdout(say ? stdout : devnull) do; righthalf18(S0, W, h[1:5], h[6], h[7]; th=h[8], l5=L5, y5=y5); end; nr = length(yr); chk = Pair{String,Float64}[]; push!(chk, "right half"=>inf.res)
    size(Wr, 1) == 10 || error("rows"); la = reduce(hcat, MB)*cons(PB, TB[fu[r][a+1] for a in 0:8, r in 1:5], "functionals of 1', 14'..17' in M", chk); Lm = TB[(r <= 5 ? la[k+1,r] : cols[r-5][k+1]) for r in 1:10, k in 1:10]; nu = gsolve(Lm, Matrix(Wr))[:,nr:-1:1]            # nu[k,i] = nu_i(t^k), stages in true order
    y = yr[nr:-1:1]; A2 = TB[RA[nr+1-j,nr+1-i] for i in 1:nr, j in 1:nr]; eta = zeros(TB, nr); rho = zeros(TB, nr, 21); for i in 1:nr; z = cons(TB[x^k for k in 1:10, x in [X; y[i]]], reshape(nu[:,i], 10, 1), "row of a right stage", chk); eta[i] = z[6]; rho[i,17:21] = z[1:5]; end
    F = TB[nu[k+1,i]/(k+1)-sum(A2[i,j]*nu[k,j] for j in 1:nr) for k in 1:9, i in 1:nr]; om = zeros(TB, nr, 21); om[:,17:21] = permutedims(cons(TB[x^k for k in 1:9, x in X], F, "left rows", chk)); push!(chk, "left rows on t"=>mx(om[:,17:21]*L.s)/mx(om))
    AL = (om+A2*rho-rho*A1)./eta; AR = TB[A2[i,j]*eta[j]/eta[i] for i in 1:nr, j in 1:nr]; c = [c1; y]; for i in 1:nr; AL[i,1] = y[i]-sum(AL[i,2:end])-sum(AR[i,:]); end; b = [vec(sum(rho, dims=1)); eta]; b[1] = 1-sum(b[2:end]); t = [zeros(TB, 16); L.s; -(rho[:,17:21]*L.s)./eta]
    say && (for k in unique(first.(chk)); println("  ", k, ": ", maximum(last(p) for p in chk if p[1] == k)); end); ([A1 zeros(TB, 21, nr); AL AR], b, c, t)
end
const S0 = (; c=u[6], D=u[7])
hid() = TB[0.2+0.4rand(), 0.6+0.4rand(), 0.4+0.4rand(), 0.3+0.4rand(), 0.6+0.4rand(), 0.2+0.2rand(), 0.75+0.3rand(), -0.4*rand()]
function sm(R); b, t = R[2], R[4]; sum(b.*t.^2)/sum(abs.(b).*t.^2); end
"tree equation: change of sign between random hidden parameters, bisection, secant method"
function solvetree(n, npair)
    hs = [hid() for _ in 1:n]; vs = [sm(whole(h)) for h in hs]; println("S ", round.(Float64.(vs), sigdigits=3)); pr = shuffle([(i, j) for i in 1:n for j in 1:n if vs[i] < 0 && vs[j] > 0]); println("pairs with a change of sign ", length(pr)); cand = Any[]
    for (i, j) in pr[1:min(end, npair)]
        H(l) = hs[i]+l*(hs[j]-hs[i]); f(l) = sm(whole(H(l))); a, b = big(0.0), big(1.0); for _ in 1:14; m = (a+b)/2; f(m) < 0 ? (a = m) : (b = m); end
        x0, x1 = a, b; f0, f1 = f(a), f(b); println("bisection ", Float64(f0), " ", Float64(f1)); max(abs(f0), abs(f1)) < 0.05 || continue
        for it in 1:30; x2 = x1-f1*(x1-x0)/(f1-f0); x0, f0 = x1, f1; x1 = x2; f1 = f(x1); abs(f1) < big(10.0)^(-DIG-40) && break; end
        R = whole(H(x1)); m = mx(R[1]); println("solution S = ", Float64(f1), " max a ", m, " max b ", mx(R[2])); flush(stdout); abs(f1) < big(10.0)^(-DIG-20) && m < 1e20 && push!(cand, (m, H(x1))); length(cand) >= 3 && break
    end
    isempty(cand) && error("tree equation not solved"); cand[argmin(first.(cand))][2]
end
h = LIN ? hid() : solvetree(25, 12); R = whole(h; say=true); A, b, c, t = R; report(A, b, c, 2:16); println("t ", round.(Float64.(t[17:end]), sigdigits=3)); println("t at stage 22 minus s6: ", Float64(t[22]-G.s6)); println("S = sum b t^2/sum |b| t^2 = ", Float64(sm(R)))
fm(x) = Printf.format(Printf.Format("%.$(DIG)e"), x); store(OPT[3], A, b, ["explicit Runge-Kutta method, $(length(b)) stages, order 19 "*(LIN ? "(linear problems only)" : "(all rooted trees)")*", numerical, $DIG digits", "two-ended: left end of type S'' over II alpha F4, right end I alpha (realization/moderate/explicit19two)", "i1 i2 i5 = $(join(ii, " ")); k d x3 x4 x5 c D y2 y1 = "*join(fm.([u; y1]), " "), "left w12 w13 = "*join(fm.([w1l; w2l]), " ")*"; right r2 r3 x6 x8 x10 w' w'' th = "*join(fm.(h), " ")], DIG)
