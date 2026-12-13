# Check B, round 8: numerical monodromy of the moving curve C(k, X) = 0 around a base point k* [N].
# All 324 sheets X_i(k) are tracked on the circle k = k* + r e^{i theta} (k = 1/(r e^{i theta}) for k* = infinity)
# by Newton continuation in ball arithmetic (Arb) at high precision. Cycles of the monodromy permutation are the
# branches; e = cycle length. On each sheet the source point (D, T, s, beta, c) is recovered from (k, X) with our
# own formulas (rows 3-6 give the cubic in D and (T, s, beta); rows 1-2 give the scale polynomials; the common
# root is selected), and tau by our round-5/6 operator code (core.jl). Winding numbers of D, T, c, tau, X along
# each closed cycle are the orders in the branch parameter t (k - k* = const t^e) [N; argument principle,
# valid when no other zero or pole lies inside the circle; checked by two radii].
using Nemo
include(joinpath(@__DIR__, "loadC.jl"))
include(joinpath(@__DIR__, "iib7.jl"))
include(joinpath(@__DIR__, "aberth.jl"))
isunit_try(x::AcbFieldElem) = !contains_zero(x)

const base = ARGS[1]; const rad = parse(BigFloat, ARGS[2]); const prec = parse(Int, ARGS[3])
const M0 = parse(Int, get(ARGS, 4, "256")); const sprec = parse(Int, get(ARGS, 5, "1200"))
const CC = AcbField(prec); const CS = AcbField(sprec)
Cint = loadC()
Rk, _ = polynomial_ring(CC, "k"); Rx, _ = polynomial_ring(CC, "x")
inf = base == "inf"
kstar = base == "inf" ? CC(0) : base == "q+" ? (CC(15) + sqrt(CC(15)) * onei(CC)) // 12 :
        base == "q-" ? (CC(15) - sqrt(CC(15)) * onei(CC)) // 12 : CC(QQ(Rational{BigInt}(parse(Rational{BigInt}, replace(base, "/" => "//")))))
# polynomials in the local coordinate: k = k* + kappa, or kappa = 1/k (reversed)
Pj = [inf ? Rk([CC(Cint[422-i, j]) for i in 1:421]) : Rk([CC(Cint[i, j]) for i in 1:421]) for j in 1:325]
function fib_poly(kap)
    kk = inf ? kap : kstar + kap
    Rx([evaluate(Pj[j], kk) for j in 1:325])
end
dPj = [derivative(p) for p in Pj]
# d/dkappa of the fibre polynomial (in the local coordinate)
fib_dpoly(kap) = (kk = inf ? kap : kstar + kap; Rx([evaluate(dPj[j], kk) for j in 1:325]))
kval(kap) = inf ? inv(kap) : kstar + kap
kappa(th) = CC(rad) * exp(CC(th) * onei(CC))
cabs(x) = abs(BigFloat(midpoint(real(x)))^2 + BigFloat(midpoint(imag(x)))^2) |> sqrt
mid(x) = CC(midpoint(real(x)), midpoint(imag(x)))

# Newton; returns the root, the number of iterations and the size of the last correction
function newton(f, df, x, sep; tol = BigFloat(2)^(-(prec ÷ 5)))
    lastdx = BigFloat(Inf)
    for it in 1:12
        dx = mid(evaluate(f, x) / evaluate(df, x))
        x = mid(x - dx)
        lastdx = cabs(dx)
        lastdx <= tol * max(sep, BigFloat(2)^(-prec ÷ 2)) && return x, it, lastdx
    end
    return x, 13, lastdx
end
mindist(xs) = [minimum(cabs(xs[i] - xs[j]) for j in eachindex(xs) if j != i) for i in eachindex(xs)]

# ---- source point from (k, X) (lower precision CS) ----
const md = moment_data()
function source_num(k, X)
    n, La, Lb = iib_moments(k, X)
    ev = AcbFieldElem[]
    for Dv in 0:3
        M, rhs = rows456(CS(Dv), n)
        u = detm3(M); cof = AcbFieldElem[]
        for col in 1:3
            Mk = copy(M); Mk[:, col] = rhs; push!(cof, detm3(Mk))
        end
        t, sg, bb = cof
        push!(ev, 6 * Dv * t * n[1] + 3 * (Dv * sg - 4 * Dv * u - 4 * t) * n[2] + (20 * u - 4 * sg - bb) * n[3])
    end
    # cubic through D = 0..3 (Newton form)
    d1 = [ev[2] - ev[1], ev[3] - ev[2], ev[4] - ev[3]]
    d2 = [(d1[2] - d1[1]) // 2, (d1[3] - d1[2]) // 2]
    d3 = (d2[2] - d2[1]) // 3
    # p(D) = ev1 + d1_1 D + d2_1 D(D-1) + d3 D(D-1)(D-2)
    a3 = d3; a2 = d2[1] - 3 * d3; a1 = d1[1] - d2[1] + 2 * d3; a0 = ev[1]
    RD, _ = polynomial_ring(CS, "D")
    Ds = roots(RD([a0, a1, a2, a3]); target = sprec ÷ 3, initial_prec = sprec, max_prec = 4 * sprec)
    best = nothing; bestr = BigFloat(Inf); second = BigFloat(Inf)
    for Dv in Ds
        Dv = CS(midpoint(real(Dv)), midpoint(imag(Dv)))
        T, s, be, _ = solve_Tsb(Dv, n)
        th = (3 * (2 * T * n[1] + (s - 4) * n[2]) + be * n[2] - 2 * Dv * (s - 3) * n[1]) * inv(2 * Dv * T)
        nn = copy(n); nn[0] = th
        P, Q = scale_polys(Dv, T, s, be, nn, md)
        RC, _ = polynomial_ring(CS, "c")
        cs = roots(RC(P); target = sprec ÷ 3, initial_prec = sprec, max_prec = 4 * sprec)
        for c in cs
            c = CS(midpoint(real(c)), midpoint(imag(c)))
            num = cabs(sum(Q[j] * c^(j - 1) for j in 1:8))
            den = sum(cabs(Q[j]) * cabs(c)^(j - 1) for j in 1:8)
            rr = num / den
            if rr < bestr
                second = bestr; bestr = rr; best = (Dv, T, s, be, c)
            elseif rr < second
                second = rr
            end
        end
    end
    Dv, T, s, be, c = best
    sp = source_point(k, X, Dv, T, s, be, c, md)
    Eres = maximum(cabs(x) for x in sp.E) / max(BigFloat(1), maximum(cabs(x) for x in sp.f))
    return (D = Dv, T = T, s = s, be = be, c = c, tau = sp.op.tau, sel = bestr, sel2 = second, Eres = Eres)
end

# ---- tracking ----
println("base $base radius $rad prec $prec sprec $sprec"); flush(stdout)
t0 = time()
f0 = fib_poly(kappa(BigFloat(0)))
cachef = joinpath(@__DIR__, "..", "data", "roots_$(replace(base, "/" => "_"))_$(ARGS[2])_$(prec).txt")
if isfile(cachef)
    xs = [CC(parse(BigFloat, split(l)[1]; precision = prec), parse(BigFloat, split(l)[2]; precision = prec)) for l in eachline(cachef)]
else
    rts, nit = aberth(f0, CC)
    xs = [mid(r) for r in rts]
    open(cachef, "w") do io
        for x in xs
            println(io, string(setprecision(() -> BigFloat(midpoint(real(x))), prec)), " ", string(setprecision(() -> BigFloat(midpoint(imag(x))), prec)))
        end
    end
end
length(xs) == 325 - 1 || println("warning: degree ", length(xs))
xs, itp, mrp = aberth_refine(f0, xs, CC; maxit = 200)
println("polished initial roots: iterations $itp, max relative correction ", Float64(mrp))
println("initial roots ", length(xs), " time ", round(time() - t0, digits = 1)); flush(stdout)
toS(x) = CS(midpoint(real(x)), midpoint(imag(x)))
function all_sources(th, xs)
    kk = toS(kval(kappa(th)))
    [source_num(kk, toS(x)) for x in xs]
end
ns = length(xs)
srcs0 = all_sources(BigFloat(0), xs)
x0 = copy(xs)
# accumulated arguments
accs = Dict(nm => zeros(BigFloat, ns) for nm in (:X, :D, :T, :c, :tau))
prev = srcs0; prevx = copy(xs)
getv(s, x, nm) = nm == :X ? x : getfield(s, nm)
th = BigFloat(0); h = 2 * BigFloat(pi) / M0; twopi = 2 * BigFloat(pi)
worst_sel = maximum(s.sel for s in srcs0); best_sel2 = minimum(s.sel2 for s in srcs0)
worst_E = maximum(s.Eres for s in srcs0); maxdarg = BigFloat(0); nsteps = 0
while th < twopi
    hh = min(h, twopi - th)
    f = fib_poly(kappa(th + hh)); df = derivative(f)
    md0 = mindist(xs)
    # tangent predictor: dX/dkappa = -C_kappa / C_X at the current point
    kap0 = kappa(th); dkap = kappa(th + hh) - kap0
    fc = fib_poly(kap0); fcx = derivative(fc); fck = fib_dpoly(kap0)
    pred = [mid(xs[i] - evaluate(fck, xs[i]) / evaluate(fcx, xs[i]) * dkap) for i in 1:ns]
    newx, it, mr = aberth_refine(f, pred, CC)
    ok = it <= 60 && all(cabs(newx[i] - pred[i]) <= md0[i] / 8 for i in 1:ns)
    if !ok
        if get(ENV, "NUMDEBUG", "0") == "1"
            bad = [(i, Float64(md0[i]), Float64(cabs(newx[i] - pred[i]))) for i in 1:ns if cabs(newx[i] - pred[i]) > md0[i] / 8]
            println("reject h=", Float64(hh), " it=$it maxrel=", Float64(mr), " bad (index, sep, move): ", bad[1:min(end, 8)]); flush(stdout)
        end
        global h = h / 2
        h < twopi / 2^20 && error("step too small at theta=$th")
        continue
    end
    srcs = all_sources(th + hh, newx)
    for nm in (:X, :D, :T, :c, :tau), i in 1:ns
        a = getv(srcs[i], newx[i], nm); b = getv(prev[i], prevx[i], nm)
        da = angle(ComplexF64(BigFloat(midpoint(real(a / b))), BigFloat(midpoint(imag(a / b)))))
        accs[nm][i] += da
        global maxdarg = max(maxdarg, abs(da))
    end
    global worst_sel = max(worst_sel, maximum(s.sel for s in srcs)); global best_sel2 = min(best_sel2, minimum(s.sel2 for s in srcs))
    global worst_E = max(worst_E, maximum(s.Eres for s in srcs))
    global xs = newx; global prev = srcs; global prevx = copy(newx); global th += hh; global nsteps += 1
    global h = min(2 * h, 2 * BigFloat(pi) / M0)
end
println("steps $nsteps time ", round(time() - t0, digits = 1), " max |darg| ", Float64(maxdarg),
        " worst selection residual ", Float64(worst_sel), " smallest second residual ", Float64(best_sel2), " worst E residual ", Float64(worst_E))
# permutation
perm = zeros(Int, ns)
md00 = mindist(x0)
for i in 1:ns
    d = [cabs(xs[i] - x0[j]) for j in 1:ns]
    j = argmin(d)
    d[j] < md00[j] / 100 || error("no clean match for sheet $i")
    perm[i] = j
end
sort(perm) == collect(1:ns) || error("not a permutation")
seen = falses(ns); cycles = Vector{Vector{Int}}()
for i in 1:ns
    seen[i] && continue
    cyc = Int[]; j = i
    while !seen[j]
        seen[j] = true; push!(cyc, j); j = perm[j]
    end
    push!(cycles, cyc)
end
fmt(x) = (z = ComplexF64(BigFloat(midpoint(real(x))), BigFloat(midpoint(imag(x)))); string(round(real(z), sigdigits = 6), (imag(z) >= 0 ? "+" : ""), round(imag(z), sigdigits = 6), "i"))
rows = []
for cyc in cycles
    e = length(cyc)
    w = Dict(nm => round(Int, sum(accs[nm][i] for i in cyc) / twopi) for nm in (:X, :D, :T, :c, :tau))
    werr = maximum(abs(sum(accs[nm][i] for i in cyc) / twopi - w[nm]) for nm in (:X, :D, :T, :c, :tau))
    s = srcs0[cyc[1]]
    push!(rows, (e, w[:X], w[:D], w[:T], w[:c], w[:tau], Float64(werr), fmt(x0[cyc[1]]), fmt(s.D), fmt(s.T), fmt(s.s), fmt(s.be), fmt(s.c), fmt(s.tau)))
end
sort!(rows, by = r -> (r[5] == 0, r[1], r[2], r[3], r[4], r[5], r[6]))
println("cycles ", length(cycles), "  sum e = ", sum(r[1] for r in rows))
println("e vX vD vT vc vtau | winding err | X D T s beta c tau at theta = 0 (first sheet)")
for r in rows
    println(join(r[1:6], " "), " | ", round(r[7], sigdigits = 2), " | ", join(r[8:end], " "))
end
# summary of scale-boundary branches (vc != 0) grouped by signature
grp = Dict{Tuple{Int,Int,Int,Int,Int,Int},Int}()
for r in rows
    r[5] == 0 && continue
    key = (r[1], r[2], r[3], r[4], r[5], r[6]); grp[key] = get(grp, key, 0) + 1
end
println("groups with vc != 0: (e, vX, vD, vT, vc, vtau) => branches, contribution")
tot = 0
for (key, cnt) in sort(collect(grp))
    contrib = key[6] > 0 ? cnt * key[6] : 0
    global tot += contrib
    println(key, " => ", cnt, ", ", contrib)
end
println("total positive tau order on vc != 0 branches: ", tot)
println("total positive tau order on vc == 0 branches: ", sum(r[6] > 0 ? r[6] : 0 for r in rows if r[5] == 0; init = 0))
println("total negative tau order (poles) on all branches: ", sum(r[6] < 0 ? -r[6] : 0 for r in rows; init = 0))
