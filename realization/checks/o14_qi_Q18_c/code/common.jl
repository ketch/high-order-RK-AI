# Shared helpers for check o14_qi_Q18_c.  The branch-2 one-end test itself is check D_a's implementation
# (branch2.jl, copied unchanged from realization/checks/o14_qi_D_a/code/jl/branch2.jl).
include("branch2.jl")
using JSON

parseq(n, d) = QQ(parse(BigInt, string(n)), parse(BigInt, string(d)))
parseqs(s) = (x = split(string(s), "/"); length(x) == 1 ? QQ(parse(BigInt, x[1])) : QQ(parse(BigInt, x[1]), parse(BigInt, x[2])))

# reduction of a rational number into a field F (error if the denominator vanishes)
function redq(F, c::QQFieldElem)
    d = F(denominator(c))
    iszero(d) && error("denominator vanishes in residue field")
    F(numerator(c)) * inv(d)
end

# evaluate a multivariate polynomial over QQ at values in a ring (vals[i] for variable i)
function evalpoly(P, vals, Rt)
    out = zero(Rt)
    for i in 1:length(P)
        ev = exponent_vector(P, i)
        t = Rt(coeff(P, i))
        for (j, e) in enumerate(ev)
            e == 0 || (t *= vals[j]^e)
        end
        out += t
    end
    out
end
# same, coefficients reduced into a residue field F first (Rt a field extension of F or a polynomial ring over one)
liftF(Rt, y) = Rt isa PolyRing ? Rt(coefficient_ring(Rt)(y)) : Rt(y)
function evalpoly_red(P, vals, Rt, F)
    out = zero(Rt)
    for i in 1:length(P)
        ev = exponent_vector(P, i)
        t = liftF(Rt, redq(F, coeff(P, i)))
        for (j, e) in enumerate(ev)
            e == 0 || (t *= vals[j]^e)
        end
        out += t
    end
    out
end

# branch-2 test at one residue shape fb over a finite field K:
# :no_repeated_scale, :all_excluded (every residue repeated scale has a partner failing all eight openings),
# or a degenerate status (:zero_shape, :rank_loss, :repeated_zero, :repeated_infinity, :not_excluded)
function test_point(K, fb)
    st, cands = repeated_scales(K, fb)
    st == :candidates || return (st, [])
    res = []
    for (c0, g, fphys, K2) in cands
        all(iszero, g) && (push!(res, (:zero_partner, nothing)); continue)
        pt = prefix_test(K2, g, fphys)
        push!(res, (all(r[2] for r in pt) ? :excluded : :survives, [(r[1], r[2], r[3]) for r in pt]))
    end
    (all(r[1] == :excluded for r in res) ? :all_excluded : :not_excluded, res)
end
summ(res) = isempty(res) ? "" : string(" ", [(r[1], r[2] === nothing ? nothing : [w[3] for w in r[2]]) for r in res])
excluded_status(st) = st in (:all_excluded, :no_repeated_scale)

function sylv(a, b, R)
    m = length(a) - 1; n = length(b) - 1
    S = zero_matrix(R, m + n, m + n)
    for i in 1:n, j in 0:m
        S[i, i+m-j] = a[j+1]
    end
    for i in 1:m, j in 0:n
        S[n+i, i+n-j] = b[j+1]
    end
    S
end
# homogeneous scale discriminant of a shape over a field: Res(dPhi/dc, dPhi/dc0) of the binary sextic
function hdisc(fv, K)
    Mv = signedM(fv)
    a = [K(KC[j]) * Mv[j] for j in 1:7]
    det(sylv([K(i + 1) * a[i+2] for i in 0:5], [K(6 - i) * a[i+1] for i in 0:5], K))
end
