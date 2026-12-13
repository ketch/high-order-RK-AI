# Residue-place tools: simple roots of a base polynomial modulo p, and the full source/trace test
# at a residue point, including scale roots in extension fields.
using Nemo

# simple roots r of h (ZZPolyRingElem) modulo p with lc(h) != 0 mod p
function simple_roots(h::ZZPolyRingElem, p::Int)
    F = Nemo.Native.GF(p)
    R, x = polynomial_ring(F, "x")
    hb = map_coefficients(c -> F(c), h; parent = R)
    degree(hb) == degree(h) || return Int[]
    hd = derivative(hb)
    rs = [r for r in roots(hb) if !iszero(hd(r))]
    return [Int(lift(ZZ, r)) for r in rs]
end

# evaluate a bivariate integer polynomial given as Dict((i,j) => coeff) at x = x0 (residue), as a
# univariate polynomial in the second variable over the field of x0
function at_first(Cd::Dict, x0, R)
    F = base_ring(R)
    dmax = maximum(k[2] for k in keys(Cd))
    cs = [zero(F) for _ in 0:dmax]
    for ((i, j), v) in Cd
        cs[j + 1] += F(v) * x0^i
    end
    return R(cs)
end
function at_second(Cd::Dict, y0, R)
    F = base_ring(R)
    dmax = maximum(k[1] for k in keys(Cd))
    cs = [zero(F) for _ in 0:dmax]
    for ((i, j), v) in Cd
        cs[i + 1] += F(v) * y0^j
    end
    return R(cs)
end
function deriv_dict(Cd::Dict, var::Int)
    out = Dict{Tuple{Int,Int},BigInt}()
    for ((i, j), v) in Cd
        e = var == 1 ? i : j
        e == 0 && continue
        k = var == 1 ? (i - 1, j) : (i, j - 1)
        out[k] = get(out, k, big(0)) + e * v
    end
    return out
end
function read_curve(path)
    Cd = Dict{Tuple{Int,Int},BigInt}()
    for l in eachline(path)
        w = split(l)
        Cd[(parse(Int, w[1]), parse(Int, w[2]))] = parse(BigInt, w[3])
    end
    return Cd
end
function to_zz2(Cd::Dict)   # ZZ[x][y]
    Zx, x = polynomial_ring(ZZ, "x")
    Zxy, y = polynomial_ring(Zx, "y")
    dmax = maximum(k[2] for k in keys(Cd))
    cs = [zero(Zx) for _ in 0:dmax]
    for ((i, j), v) in Cd
        cs[j + 1] += ZZ(v) * x^i
    end
    return Zxy(cs), Zx, Zxy
end

# Test all common scale roots at a residue source point. `source` maps (field elements) -> (D, T, s, be, n)
# in that field. Returns a named tuple with the scale gcd degree and the trace values, or throws.
# Requires: P of full degree 6 with nonzero constant coefficient (unit leading coefficient is automatic
# when the computation succeeds without division by zero; the constant coefficient is checked).
function scale_trace_test(p::Int, source; strip_c::Int = 0, sP::Int = strip_c, sQ::Int = strip_c)
    F = Nemo.Native.GF(p)
    D, T, s, be, n = source(F)
    P, Q = scale_polys(D, T, s, be, n)
    R, x = polynomial_ring(F, "c")
    Pp = R(P[(sP + 1):end]); Qp = R(Q[(sQ + 1):end])
    degree(Pp) == 6 - sP || return (ok = false, why = "P degree drop")
    iszero(coeff(Pp, 0)) && return (ok = false, why = "P constant zero")
    G = gcd(Pp, Qp)
    degree(G) == 0 && return (ok = true, gdeg = 0, taus = [], why = "no common scale")
    degree(gcd(G, derivative(G))) == 0 || return (ok = false, why = "scale gcd not squarefree")
    taus = []
    for (g, e) in factor(G)
        k = degree(g)
        if k == 1
            c0 = -coeff(g, 0) // coeff(g, 1)
            st, tau, _ = trace_at(D, T, c0, s, be, n)
            push!(taus, (k, st, tau))
        else
            Fq, w = finite_field(p, k, "w")
            Dq, Tq, sq, beq, nq = source(Fq)
            Rq, xq = polynomial_ring(Fq, "c")
            gq = map_coefficients(c -> Fq(lift(ZZ, c)), g; parent = Rq)
            for c0 in roots(gq)
                st, tau, _ = trace_at(Dq, Tq, c0, sq, beq, nq)
                push!(taus, (k, st, tau))
            end
        end
    end
    allok = all(t[2] == :ok && !iszero(t[3]) for t in taus) && length(taus) == degree(G)
    return (ok = allok, gdeg = degree(G), taus = taus, why = allok ? "all traces units" : "trace zero or failure")
end
