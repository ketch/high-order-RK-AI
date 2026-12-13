# Flag pair of the regular chart rebuilt from h, q (lines 7-18 of regular_polys.txt), as in
# realization/checks/o14_branch2_b/jl/regular.jl: pencil f = h + lambda q, flag minors A_i + lambda B_i = 0,
# (A_i, B_i) = d_i (m, n); fstar = n h - m q = content * v.  Requires ff.jl (QA, alpha, parse_bivar).
const R2, (kk, xx) = polynomial_ring(QQ, ["k", "x"])
function to_mpoly(d::Dict)
    s = zero(R2)
    for ((i, j), c) in d; s += c * kk^i * xx^j; end
    s
end
function mpoly_to_byx(P)
    P == 0 && return [zero(QA)]
    dx = degree(P, 2)
    out = [zero(QA) for _ in 0:dx]
    for (c, e) in zip(coefficients(P), exponent_vectors(P))
        out[e[2]+1] += c * alpha^e[1]
    end
    out
end

function flag_data(path)
    Ls = readlines(path)
    hv = [to_mpoly(parse_bivar(Ls[6+i])) for i in 1:6]     # coefficients of t^0..t^5
    qv = [to_mpoly(parse_bivar(Ls[12+i])) for i in 1:6]
    v = [to_mpoly(parse_bivar(Ls[1+i])) for i in 1:5]
    @assert iszero(hv[1]) && isone(hv[6]) "h = (t - x) q4 has zero constant term and is monic of degree 5"
    @assert iszero(qv[1]) && iszero(qv[6]) "q has degree <= 4 and zero constant term"
    coeffs_range(a, lo, hi) = [(i + 1 <= length(a)) ? a[i+1] : zero(R2) for i in lo:hi]
    Jint(a) = vcat([zero(R2)], [a[i] * QQ(1, i) for i in eachindex(a)])
    tshift(a) = vcat([zero(R2)], a)
    cols0 = [hv, qv, tshift(hv), tshift(qv)]
    function minors5(lastcol)
        M = [coeffs_range(c, 1, 6) for c in vcat(cols0, [lastcol])]
        [det(matrix(R2, 5, 5, [M[c][r] for r in 1:6 if r != del for c in 1:5])) for del in 1:6]
    end
    Am = minors5(Jint(hv)); Bm = minors5(Jint(qv))
    i0 = findfirst(!iszero, Bm)
    gg = gcd(Am[i0], Bm[i0]); m = divexact(Am[i0], gg); n = divexact(Bm[i0], gg)
    for i in 1:6
        @assert Am[i] * n == Bm[i] * m
    end
    fstar = [n * hv[i] - m * qv[i] for i in 1:6]
    @assert iszero(fstar[1])
    cont = reduce(gcd, fstar[2:6])
    vv_ = [divexact(fstar[i+1], cont) for i in 1:5]
    r = divexact(v[1], vv_[1])
    @assert is_constant(r) && all(v[i] == r * vv_[i] for i in 1:5) "loaded v is not a constant multiple of fstar/cont"
    @assert fstar[6] == n "t^5 coefficient of fstar is n (h monic quintic, q quartic)"
    println("[X] flag pair rebuilt: deg(m) = ", degrees(m), ", deg(n) = ", degrees(n), "; content of fstar: ",
            factor(cont), "; loaded v = (", r, ") * fstar / content; hence n = content * v_5 / (", r, ")")
    ds = [iszero(Am[i]) ? divexact(Bm[i], n) : divexact(Am[i], m) for i in 1:6]
    @assert all(Am[i] == ds[i] * m && Bm[i] == ds[i] * n for i in 1:6)
    d = reduce(gcd, ds)
    println("[X] flag minors (A_i, B_i) = d_i (m, n); gcd of the d_i: ", factor(d), " (bidegree ", degrees(d), ")")
    (m = m, n = n, cont = cont, Am = Am, Bm = Bm, d = d, hv = hv, qv = qv)
end

