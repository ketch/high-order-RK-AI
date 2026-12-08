# build43.jl IN LINE OUT DIGITS SEED [lin]: explicit tableau with 43 stages, order 19, from a line "i1 i2 pm k d x3 x4 x5 c D y1" of find43.jl.  The tree equation sum b t^2 = 0 is solved for hidden parameters (option lin: random hidden parameters, not solved)
const OPT = copy(ARGS); const DIG = parse(Int, OPT[4]); include("blib.jl"); include("leftA.jl"); include("leftS.jl"); include("halfS.jl"); const LIN = length(OPT) > 5
const PF = ceil(Int, 3.33*(DIG+120)); setprecision(BigFloat, PF); Random.seed!(parse(Int, OPT[5])); q = split(readlines(OPT[1])[parse(Int, OPT[2])]); i1, i2, pm = round.(Int, parse.(Float64, q[1:3])); u = parse.(TB, q[4:10]); y1 = parse(TB, q[11])
ba(u) = (r = Groots(v0k(u[1])[1]); d = u[2]; base([d*r[i1], d*r[i2], d*u[3], d*u[4], d*u[5]], u[6], u[7])); g(u) = (S = ba(u); K = core(S, pm); [K.e5, K.Cd, fin(S, K, one(eltype(u))*y1).F]); u = refine(g, u, 3, DIG); S = ba(u); K = core(S, pm); W = fin(S, K, y1); d = u[2]
L0 = leftS(u[1], i1, i2, u[3], u[4], u[5]); p8 = (L0.v0*ev(L0.h, big(1.0))-L0.h*ev(L0.v0, big(1.0)))[2:end]; x8 = sort([x for x in rroots(p8) if abs(x-1) > 1e-6 && abs(x-u[1]) > 1e-6], by=x->abs(x-0.5))[1]; L = (; L0..., x8); println("left: k ", Float64(u[1]), " x ", Float64.(d*L.x), " s ", Float64.(L.s), " x8 ", Float64(d*x8))
w1l, w2l = TB(0.35+0.2rand()), TB(1.1+0.3rand()); A1, c1 = halfS(L, d, w1l, w2l; quiet=true)
# l5 = T - p5*(cubic) in the span of the functionals V (as functionals on V_8)
o = one(TB); M = TB[x^k for x in d*L.x, k in 1:5]; T5 = TB[0; M\L.s]; p5 = S.p; mono(a) = [zeros(TB, a); o]; cols = [[tmk(p5, j) for j in 0:3]; W.V]; AM = TB[pair(mono(a), f) for a in 1:8, f in cols]; zc = lsq(AM, TB[pair(mono(a), T5) for a in 1:8], 8); l5 = pad(T5, 12); for j in 1:4; global l5 -= zc[j]*pad(tmk(p5, j-1), 12); end; println("l5 vs s: ", Float64(maximum(abs.([ev(l5, x) for x in d*L.x]-L.s))))
y5 = TB(0.45+0.3rand()); tl = zeros(TB, 21); tl[17:21] = L.s; lv = [1; 17:21]
function whole(h; say=false)
    r = redirect_stdout(say ? stdout : devnull) do
        RA, Wr, fu, yr, inf = righthalf18(S, W, h[1:5], h[6], h[7]; th=h[8], l5=l5, y5=h[9]); F = dualpol(Wr, fu, 9); A, b, c, rho, eta = joinhalves(A1, c1, lv, RA, F, yr; kmax=9); t = [tl; [-sum(rho[i,:].*tl)/eta[21+i] for i in 1:22]]; (A, b, c, t)
    end; r
end
hid() = TB[0.2+0.4rand(), 0.6+0.4rand(), 0.4+0.4rand(), 0.3+0.4rand(), 0.6+0.4rand(), 0.2+0.2rand(), 0.75+0.3rand(), -0.4*rand(), 0.2+0.6rand()]; sm(R) = (b, t = R[2], R[4]; sum(b.*t.^2)/sum(abs.(b).*t.^2))
h = hid(); if !LIN
    setprecision(BigFloat, PF); ok = false; hs = [h]; vs = [sm(whole(h))]; println("S ", Float64(vs[1])); for k in 1:24; push!(hs, hid()); push!(vs, sm(whole(hs[end]))); print(round(Float64(vs[end]), sigdigits=3), " "); end; println(); pr = [(i, j) for i in 1:25 for j in 1:25 if vs[i] < 0 && vs[j] > 0]; println("pairs with a change of sign ", length(pr)); shuffle!(pr); cand = Any[]
    for (i, j) in pr[1:min(end, 12)]; a, b = big(0.0), big(1.0); ha, hb = hs[i], hs[j]; H(l) = ha+l*(hb-ha); fa = vs[i]; for _ in 1:14; m = (a+b)/2; f = sm(whole(H(m))); f*fa > 0 ? (a = m) : (b = m); end; fa, fb = sm(whole(H(a))), sm(whole(H(b))); max(abs(fa), abs(fb)) < 0.05 || continue; x0, x1, f0, f1 = a, b, fa, fb; for it in 1:30; x2 = x1-f1*(x1-x0)/(f1-f0); x0, f0 = x1, f1; x1 = x2; f1 = sm(whole(H(x1))); abs(f1) < big(10.0)^(-DIG-40) && break; end; R = whole(H(x1)); q = Float64(maximum(abs.(R[1]))); println("solution S = ", Float64(f1), " max a ", q, " max b ", Float64(maximum(abs.(R[2])))); abs(f1) < big(10.0)^(-DIG-20) && push!(cand, (q, H(x1))); length(cand) >= 3 && break; end
    isempty(cand) && error("tree equation not solved"); global h = cand[argmin(first.(cand))][2]
end
A, b, c, t = whole(h; say=true); report(A, b, c, 2:16); println("sum b t^2 ", Float64(sum(b.*t.^2)), " relative ", Float64(sm((A, b, c, t))))
fm(x) = Printf.format(Printf.Format("%.$(DIG)e"), x); store(OPT[3], A, b, ["explicit Runge-Kutta method, $(length(b)) stages, order 19 "*(LIN ? "(linear problems only)" : "(all rooted trees)")*", numerical, $DIG digits", "two-ended: left end of type S'' over II alpha F4, right end I alpha (realization/moderate/explicit18two)", "i1 i2 pm = $i1 $i2 $pm; k d x3 x4 x5 c D y1 = "*join(fm.([u; y1]), " "), "left w12 w13 = "*join(fm.([w1l; w2l]), " ")*"; right r2 r3 x6 x8 x10 w' w'' th y5 = "*join(fm.(h), " ")], DIG)
