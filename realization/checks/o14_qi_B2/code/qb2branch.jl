# Task B2 (o14_qi_B2): exact Newton-Puiseux branches of the moving curve C(k, X) at a point (k*, X*), and along each
# branch the orders of X, E3, n6, D, u, T, c, s, beta, delta, of the round-10 determinant h and of the reflected trace
# tau, computed with exact Laurent series over the branch's number field.
#
# New here (relative to check B of round 10, branch10.jl, whose tree / series / tau code is reused unchanged):
#  * exact parsing of X* (rationals "p/q", no floating point);
#  * a faster initial table: when X* = alpha k* + beta with alpha, beta rational, we first change the chart over Q,
#    C'(k, Y) = C(k, Y + alpha k + beta) (an automorphism of the plane, so places correspond one to one), and the
#    table at (k*, 0) is then the Taylor expansion of each Y-column at k*. For an algebraic k* the Taylor
#    coefficients are p^(l)(k)/l! reduced modulo the minimal polynomial of k* (FLINT polynomial remainders over Q),
#    which avoids evaluating degree-744 polynomials in the number field.
#  * per leaf: number of places (= absolute degree of the leaf field when the leaf is simple, summed over the
#    conjugate base points) and contribution (places * v(tau)).
#
# usage: qb2branch.jl NAME BASE XSTAR S [ONLY]
#   BASE  = ascending integer coefficients "c0,c1,..." of an irreducible polynomial in k (finite k* only)
#   XSTAR = "x0" or "x0,x1": X* = x0 + x1 k*, rationals written p/q
#   S     = rows of the initial table (precision in k - k*)
#   ONLY  = optional ";"-separated list of leaf strings to expand in the series stage
# ENV: PRUNEDEG, SCAP (tree), SERIES (relative precisions, e.g. "20,40"), MAXDEG (largest leaf field for series)
include(joinpath(@__DIR__, "loadC.jl"))
include(joinpath(@__DIR__, "puiseux.jl"))
include(joinpath(@__DIR__, "branchseries.jl"))
include(joinpath(@__DIR__, "setup10.jl"))

name = ARGS[1]; basespec = ARGS[2]; xspec = ARGS[3]; S = parse(Int, ARGS[4])
only = length(ARGS) >= 5 ? ARGS[5] : ""
function parseq(s)
    p = split(strip(s), "/")
    length(p) == 1 ? QQ(parse(BigInt, p[1])) : QQ(parse(BigInt, p[1]), parse(BigInt, p[2]))
end
cf = [parse(BigInt, x) for x in split(basespec, ",")]
basepoly = Qx([QQ(c) for c in cf])
length(cf) >= 2 || error("constant base polynomial")
if length(cf) == 2
    K0 = qfield(); a0 = K0(-QQ(cf[1], cf[2]))
else
    K0, a0 = number_field(basepoly, "a")
end
xs = [parseq(x) for x in split(xspec, ",")]
length(xs) <= 2 || error("X* must be x0 + x1 k*")
xal = length(xs) == 2 ? xs[2] : QQ(0); xbe = xs[1]
xstar = xbe + xal * a0
println("[$name] base ", string(basepoly), "  (base field degree $(degree(K0)))  X* = $xbe + ($xal) k* = $xstar  S = $S")
t0 = time()
Cint = loadC()
cols = [Qx([QQ(Cint[i, j]) for i in 1:421]) for j in 1:325]       # cols[j+1] = coefficient of X^j
# chart change Y = X - (xal k + xbe): Horner in (Y + g), g = xal k + xbe, over Q[k]
g = Qx([xbe, xal])
P = [cols[325]]
for j in 324:-1:1
    new = Vector{typeof(g)}(undef, length(P) + 1)
    new[1] = g * P[1] + cols[j]
    for i in 2:length(P); new[i] = P[i-1] + g * P[i]; end
    new[end] = P[end]
    global P = new
end
length(P) == 325 || error("chart change")
println("chart change done: max k-degree ", maximum(degree.(P)), "; ", round(time() - t0, digits = 1), " s"); flush(stdout)
# check of the chart change at a few rational points: C'(k, Y) = C(k, Y + g(k))
for (kq, yq) in [(QQ(3, 7), QQ(-2, 5)), (QQ(11, 3), QQ(1, 13))]
    lhs = sum(evaluate(P[j], kq) * yq^(j - 1) for j in 1:325)
    xq0 = yq + evaluate(g, kq)
    rhs = sum(evaluate(cols[j], kq) * xq0^(j - 1) for j in 1:325)
    lhs == rhs || error("chart change check failed")
end
# Taylor coefficients of each Y-column at k* (rows l = 0..S-1)
mK = basepoly
function kexp(p)
    out = typeof(a0)[]
    if degree(K0) == 1
        sh = p(Qx([coeff(a0, 0), QQ(1)]))
        return [K0(coeff(sh, l)) for l in 0:S-1]
    end
    d = p
    for l in 0:S-1
        r = rem(d, mK)
        push!(out, sum(coeff(r, i) * a0^i for i in 0:degree(r); init = zero(K0)))
        d = derivative(d) * QQ(1, l + 1)
    end
    out
end
KE = [kexp(P[j]) for j in 1:325]
println("Taylor table done; ", round(time() - t0, digits = 1), " s"); flush(stdout)
Ky, Yv = polynomial_ring(K0, "Y")
fib = sum(KE[j][1] * Yv^(j - 1) for j in 1:325)
println("fibre degree ", degree(fib), " (sheets at X = infinity: ", 324 - degree(fib), ")")
function mult_at0(f)
    m = 0
    while m <= degree(f) && iszero(coeff(f, m)); m += 1; end
    m
end
mu = mult_at0(fib)
println("multiplicity of X* in the fibre: $mu")
mu >= 1 || error("X* is not on the fibre")
G = [KE[j][l+1] for l in 0:S-1, j in 1:325]
nd = Node(K0, G, S, Step[], "", [a0, K0(0)])
empty!(PRUNED)
leaves = expand(nd)
tot = sum(p[2] for p in PRUNED; init = 0) ÷ degree(K0)
for lf in leaves
    E = prod(s.e for s in lf.path; init = 1)
    global tot += E * (degree(lf.L) ÷ degree(K0))
    isq(x) = all(iszero(coeff(x, i)) for i in 1:degree(parent(x))-1)
    roots_txt = join([s.e == 1 && isq(s.be) ? string(coeff(s.be, 0)) : "*" for s in lf.path], ",")
    println("  leaf:", lf.desc, "  e=$E  absdeg=$(degree(lf.L))  places(all conjugates)=$(degree(lf.L))  S=$(lf.S)  rational edge roots W/t: ", roots_txt)
end
println("  sheets accounted (per base root): $tot of $mu; tree time ", round(time() - t0, digits = 1), " s"); flush(stdout)

# ---- our polynomials (check B of round 8 / 10) ----
B = build()
coefD(p, i) = (q = zero(RR); for (cf, ex) in zip(coefficients(p), exponent_vectors(p)); ex[3] == i && (q += cf * kk^ex[1] * XX^ex[2]); end; q)
E3poly = divexact(coefD(B.E, 3), B.gE)
npoly = B.n
upoly = B.u
deltapoly = kk * (6 * XX^2 - 15 * XX + 10) - 4 * XX^3 + 9 * XX^2 - 5 * XX
function evalp(p, k, X, Dv)
    R = parent(k); acc = zero(R)
    kp = Dict{Int,Any}(0 => one(R)); xp = Dict{Int,Any}(0 => one(R)); dp = Dict{Int,Any}(0 => one(R))
    pw(d, x, e) = get!(d, e) do; x^e; end
    for (cf, ex) in zip(coefficients(p), exponent_vectors(p))
        ex[4] == 0 || error("c in polynomial")
        acc += psconst(R, cf) * pw(kp, k, ex[1]) * pw(xp, X, ex[2]) * pw(dp, Dv, ex[3])
    end
    acc
end
const A6 = [54, -675, 3300, -7425, 7722, -3003]
const G6 = [54 * A6[j] + (j + 1) * (j < 6 ? A6[j+1] : 0) for j in 1:6]
vv(x) = isempty(x.c) ? typemax(Int) : x.v
function psdet(Min)
    M = copy(Min); n = size(M, 1); d = one(M[1, 1]); sgn = 1
    for col in 1:n
        best = (typemax(Int), 0, 0)
        for r in col:n, c in col:n
            vv(M[r, c]) < best[1] && (best = (vv(M[r, c]), r, c))
        end
        best[1] == typemax(Int) && return nothing
        _, r0, c0 = best
        if r0 != col; M[col, :], M[r0, :] = M[r0, :], M[col, :]; sgn = -sgn; end
        if c0 != col; M[:, col], M[:, c0] = M[:, c0], M[:, col]; sgn = -sgn; end
        p = M[col, col]; d = d * p; ip = inv(p)
        for r in col+1:n
            f = M[r, col] * ip
            for c in col+1:n
                M[r, c] = M[r, c] - f * M[col, c]
            end
        end
    end
    sgn == 1 ? d : -d
end
function hdet(n, c, T)
    U = [c^(j - 1) * n[j] for j in 1:6]
    U0 = sum(A6[j] * U[j] for j in 1:6)
    M = [j * c * T * (j == 1 ? U0 : U[j-1]) - j * U[j] for j in 1:6]
    M0 = sum(A6[j] * M[j] for j in 1:6)
    ell(V, V0) = [j * (j == 1 ? V0 : V[j-1]) for j in 1:6]
    Hop(V, V0) = [j == 1 ? sum(G6[i] * V[i] for i in 1:6) : (j == 2 ? 2 * V0 : j * (j - 1) * V[j-2]) for j in 1:6]
    rows = [U, M, ell(U, U0), ell(M, M0), Hop(U, U0), Hop(M, M0)]
    psdet([rows[r][j] for r in 1:6, j in 1:6])
end
lv(x) = x === nothing ? "undet" : (isempty(x.c) ? ">=$(absprec(x))" : string(x.v))
# leading coefficient visible and a unit of the leaf field (nonzero)
lead_ok(x) = x !== nothing && !isempty(x.c) && !iszero(x.c[1])

if get(ENV, "SERIES", "0") != "0"
    PRECS = [parse(Int, x) for x in split(ENV["SERIES"], ",")]
    maxdeg = parse(Int, get(ENV, "MAXDEG", "16"))
    for lf in leaves
        E = prod(s.e for s in lf.path; init = 1)
        if only != "" && !any(o -> startswith(strip(lf.desc), strip(o)), split(only, ";"))
            continue
        end
        if degree(lf.L) > maxdeg
            println("RESULT [$name] leaf:", lf.desc, " (roots ", join([s.e == 1 && all(iszero(coeff(s.be, i)) for i in 1:degree(parent(s.be))-1) ? string(coeff(s.be, 0)) : "*" for s in lf.path], ","), ") | e=$E absdeg=$(degree(lf.L)) | skipped (field degree)"); flush(stdout); continue
        end
        done = false
        for prec in PRECS
            t1 = time()
            local R, k, X, found
            try
                R, k, X, Pq, Aa = branch_kX(lf, "fin", prec)
                X = X + psconst(R, xal) * k + psconst(R, xbe)      # back to the original chart
                found = branch_source(R, k, X)
            catch err
                println("  leaf ", lf.desc, ": failed at precision $prec: ", sprint(showerror, err)); flush(stdout); continue
            end
            if length(found) != 1
                println("  leaf ", lf.desc, ": ", length(found), " source solutions at precision $prec"); flush(stdout); continue
            end
            f = found[1]
            local tau, h, nprim, E3v, uv, dl, Eok, dH
            try
                nprim = [evalp(npoly[j], k, X, one(R)) for j in 1:6]
                E3v = evalp(E3poly, k, X, one(R))
                uv = evalp(upoly, k, X, f.D)
                dl = evalp(deltapoly, k, X, one(R))
                h = hdet(nprim, f.c, f.T)
                sp = source_point(k, X, f.D, f.T, f.s, f.be, f.c, MD; want_op = false)
                Eok = all(x -> isempty(x.c), sp.E)
                tau, dH = tau_ps(sp.f, sp.u)
            catch err
                println("  leaf ", lf.desc, ": evaluation failed at precision $prec: ", sprint(showerror, err)); flush(stdout); continue
            end
            ok = Eok && lead_ok(h) && lead_ok(tau)
            km = k - psconst(R, lf.img[1])
            println("RESULT [$name] leaf:", lf.desc, " (roots ", join([s.e == 1 && all(iszero(coeff(s.be, i)) for i in 1:degree(parent(s.be))-1) ? string(coeff(s.be, 0)) : "*" for s in lf.path], ","), ") | e=$E absdeg=$(degree(lf.L)) places=$(degree(lf.L)) | prec $prec | ord(k-k*) ", lv(km),
                    " | vals X E3 n6 D u T c s beta delta: ",
                    join([lv(X), lv(E3v), lv(nprim[6]), lv(f.D), lv(uv), lv(f.T), lv(f.c), lv(f.s), lv(f.be), lv(dl)], " "),
                    " | v(h) ", lv(h), " | v(tau) ", lv(tau), " | v(detH) ", lv(dH), " | identity ok $Eok | okD $(f.okD) okc $(f.okc) | ",
                    "contribution ", ok ? string(degree(lf.L) * tau.v) : "?", " | ", round(time() - t1, digits = 1), " s")
            flush(stdout)
            ok && (done = true; break)
        end
        done || println("RESULT [$name] leaf:", lf.desc, " | e=$E absdeg=$(degree(lf.L)) | NOT DETERMINED at precisions $PRECS")
    end
end
println("[$name] finished, total time ", round(time() - t0, digits = 1), " s")
