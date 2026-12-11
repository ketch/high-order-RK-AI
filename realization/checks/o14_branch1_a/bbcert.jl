# bbcert.jl -- exact border-basis certificate for branch 1 of order 14 with 24 stages (check A).
#
# Independent of the author's python-flint code: Julia, GMP integers (Base.BigInt), own parsing,
# own construction of the border normal forms, fraction-free vectors with one common denominator.
#
# Notation. x = (Y, c, b), Q[x] with Singular's dp order (degrevlex, Y > c > b).  Gr = the author's
# reduced basis (input data only).  O = monomials not divisible by any leading monomial of Gr
# (an order ideal), dO = border {x_i s : s in O} \ O.  For each border monomial beta a vector
# NF(beta) in Q^O; B = {beta - NF(beta)} (border prebasis).  M_i = formal multiplication matrices
# (column s: e_{x_i s} if x_i s in O, else NF(x_i s)).  phi(f) = f(M) e_1 (e_1 = the vector of 1 in O).
# If the M_i commute, phi is a Q[x]-module map onto Q^O with kernel <B>, and dim Q[x]/<B> = |O|.
module BB

using Serialization

const libgmp = Base.GMP.libgmp
addmul!(x::BigInt, a::BigInt, b::BigInt) =
    ccall((:__gmpz_addmul, libgmp), Cvoid, (Ref{BigInt}, Ref{BigInt}, Ref{BigInt}), x, a, b)
divexact!(x::BigInt, a::BigInt, b::BigInt) =
    ccall((:__gmpz_divexact, libgmp), Cvoid, (Ref{BigInt}, Ref{BigInt}, Ref{BigInt}), x, a, b)

const Mono = NTuple{3,Int}
const VARIDX = Dict('Y' => 1, 'c' => 2, 'b' => 3)

dpkey(e::Mono) = (e[1] + e[2] + e[3], -e[3], -e[2], -e[1])   # larger key = larger monomial (dp)
unitm(i) = ntuple(j -> j == i ? 1 : 0, 3)
madd(a::Mono, b::Mono) = (a[1] + b[1], a[2] + b[2], a[3] + b[3])
msub(a::Mono, b::Mono) = (a[1] - b[1], a[2] - b[2], a[3] - b[3])
divides(a::Mono, b::Mono) = a[1] <= b[1] && a[2] <= b[2] && a[3] <= b[3]

# ---------------------------------------------------------------- parsing (Singular / sympy syntax)
function parse_term(t::AbstractString)
    coef = big(1) // big(1)
    e = [0, 0, 0]
    for f in split(t, '*')
        isempty(f) && error("empty factor in term: " * t[1:min(end, 80)])
        if isdigit(f[1])
            if occursin('/', f)
                n, d = split(f, '/')
                coef *= parse(BigInt, n) // parse(BigInt, d)
            else
                coef *= parse(BigInt, f) // 1
            end
        else
            haskey(VARIDX, f[1]) || error("unknown variable in factor " * f)
            v = VARIDX[f[1]]
            if length(f) == 1
                e[v] += 1
            else
                f[2] == '^' || error("bad factor " * f)
                e[v] += parse(Int, f[3:end])
            end
        end
    end
    return (e[1], e[2], e[3]), coef
end

function parse_poly(s::AbstractString)
    s = replace(s, " " => "", "\n" => "")
    occursin('(', s) && error("parenthesis in input")
    p = Dict{Mono,Rational{BigInt}}()
    i = 1; n = lastindex(s)
    while i <= n
        j = i + 1
        while j <= n && s[j] != '+' && s[j] != '-'
            j += 1
        end
        t = s[i:j-1]
        sg = 1
        if t[1] == '+'; t = t[2:end]
        elseif t[1] == '-'; t = t[2:end]; sg = -1
        end
        e, c = parse_term(t)
        haskey(p, e) && error("repeated monomial")
        p[e] = sg * c
        i = j
    end
    return Dict(k => v for (k, v) in p if !iszero(v))
end

leadmono(p) = argmax(dpkey, collect(keys(p)))

"integer multiple of p (clear denominators), as Dict{Mono,BigInt}"
function intpoly(p)
    L = reduce(lcm, (denominator(c) for c in values(p)); init = big(1))
    Dict(k => numerator(c * L) for (k, c) in p)
end

# ---------------------------------------------------------------- vectors N/d (fraction-free)
mutable struct QV
    num::Vector{BigInt}
    den::BigInt
end
Base.copy(v::QV) = QV([copy(x) for x in v.num], copy(v.den))
zeroqv(n) = QV([big(0) for _ in 1:n], big(1))
function unitqv(n, i)
    v = zeroqv(n); v.num[i] = big(1); v
end
iszeroqv(v::QV) = all(iszero, v.num)
nnz(v::QV) = count(!iszero, v.num)
maxbits(v::QV) = maximum((ndigits(x, base = 2) for x in v.num if !iszero(x)); init = 0)

function normalize!(v::QV)
    if iszeroqv(v)
        v.den = big(1); return v
    end
    if v.den < 0
        v.den = -v.den
        for x in v.num; Base.GMP.MPZ.neg!(x); end
    end
    g = copy(v.den)
    for x in v.num
        iszero(x) && continue
        g = gcd(g, x)
        isone(g) && return v
    end
    for x in v.num
        iszero(x) || divexact!(x, x, g)
    end
    divexact!(v.den, v.den, g)
    return v
end

"sum_t c_t * v_t for integer c_t and vectors v_t (exact; one common denominator)"
function lincomb(cs::Vector{BigInt}, vs::Vector{QV}, n::Int)
    D = big(1)
    for (c, v) in zip(cs, vs)
        iszero(c) || (D = lcm(D, v.den))
    end
    out = zeroqv(n); out.den = D
    for (c, v) in zip(cs, vs)
        iszero(c) && continue
        f = c * div(D, v.den)
        for k in 1:n
            iszero(v.num[k]) || addmul!(out.num[k], v.num[k], f)
        end
    end
    normalize!(out)
end

# ---------------------------------------------------------------- the border structure
struct Op                       # formal multiplication matrix M_x
    tgt::Vector{Int}            # tgt[s] > 0: x*O[s] = O[tgt[s]]; 0: border column
    cols::Vector{Vector{BigInt}}# for border s: numerators scaled to the common denominator L
    L::BigInt
end

struct Structure
    O::Vector{Mono}
    idx::Dict{Mono,Int}
    border::Vector{Mono}
    nf::Dict{Mono,QV}           # border normal forms
    ops::Vector{Op}
end

"multiplication by x_i using the border normal forms in nfd (used while building them)"
function mulvar_raw(i, v::QV, O, idx, nfd)
    n = length(O)
    cs = BigInt[]; vs = QV[]
    shifted = zeroqv(n); shifted.den = copy(v.den)
    for s in 1:n
        iszero(v.num[s]) && continue
        u = madd(O[s], unitm(i))
        if haskey(idx, u)
            shifted.num[idx[u]] = copy(v.num[s])
        else
            haskey(nfd, u) || error("border normal form missing for $u")
            w = nfd[u]
            push!(cs, copy(v.num[s])); push!(vs, QV(w.num, w.den * v.den))
        end
    end
    push!(cs, big(1)); push!(vs, shifted)
    lincomb(cs, vs, n)
end

function build(Gr::Vector{Dict{Mono,Rational{BigInt}}}; log = println)
    LM = Mono[]
    G = Dict{Mono,Rational{BigInt}}[]
    for g in Gr
        l = leadmono(g)
        lc = g[l]
        push!(LM, l); push!(G, Dict(k => v / lc for (k, v) in g))
    end
    length(unique(LM)) == length(LM) || error("repeated leading monomials")
    P = [minimum((l[i] for l in LM if sum(l) == l[i]); init = typemax(Int)) for i in 1:3]
    all(<(typemax(Int)), P) || error("leading ideal not zero-dimensional (no pure power)")
    O = Mono[]
    for a in 0:P[1]-1, b in 0:P[2]-1, c in 0:P[3]-1
        m = (a, b, c)
        any(l -> divides(l, m), LM) || push!(O, m)
    end
    sort!(O, by = dpkey)
    O[1] == (0, 0, 0) || error("1 is not standard")
    idx = Dict(m => i for (i, m) in enumerate(O))
    for m in O, i in 1:3
        m[i] > 0 && (haskey(idx, msub(m, unitm(i))) || error("O not an order ideal"))
    end
    # minimal generators of the leading ideal = LM of Gr? (reduced basis)
    for (j, l) in enumerate(LM)
        any(k -> k != j && divides(LM[k], l), eachindex(LM)) && error("Gr not minimal")
    end
    LMset = Dict(l => j for (j, l) in enumerate(LM))
    border = unique([madd(s, unitm(i)) for s in O for i in 1:3 if !haskey(idx, madd(s, unitm(i)))])
    sort!(border, by = dpkey)
    log("|O| = ", length(O), ", |border| = ", length(border), ", |Gr| = ", length(Gr),
        ", pure powers ", P)
    n = length(O)
    nfd = Dict{Mono,QV}()
    nlm = 0; nrec = 0
    for beta in border
        if haskey(LMset, beta)
            g = G[LMset[beta]]
            D = reduce(lcm, (denominator(c) for (k, c) in g if k != beta); init = big(1))
            v = zeroqv(n); v.den = D
            for (k, c) in g
                k == beta && continue
                haskey(idx, k) || error("tail of Gr element not standard (basis not reduced)")
                v.num[idx[k]] = -numerator(c * D)
            end
            nfd[beta] = normalize!(v); nlm += 1
        else
            # choose the LAST variable y with beta/y non-standard (beta/y is then a border monomial)
            y = 0
            for i in 3:-1:1
                if beta[i] > 0 && !haskey(idx, msub(beta, unitm(i)))
                    y = i; break
                end
            end
            y == 0 && error("border monomial $beta is a minimal generator but not a leading monomial")
            nfd[beta] = mulvar_raw(y, nfd[msub(beta, unitm(y))], O, idx, nfd); nrec += 1
        end
    end
    log("border normal forms: ", nlm, " from Gr, ", nrec, " by multiplication")
    ops = Op[]
    for i in 1:3
        tgt = zeros(Int, n)
        L = big(1)
        for s in 1:n
            u = madd(O[s], unitm(i))
            if haskey(idx, u)
                tgt[s] = idx[u]
            else
                L = lcm(L, nfd[u].den)
            end
        end
        cols = [BigInt[] for _ in 1:n]
        for s in 1:n
            tgt[s] > 0 && continue
            w = nfd[madd(O[s], unitm(i))]
            f = div(L, w.den)
            cols[s] = [x * f for x in w.num]
        end
        nb = count(==(0), tgt)
        log("M_", "Ycb"[i], ": ", nb, " border columns, common denominator ", ndigits(L, base = 2),
            " bits, max column entry ", maximum(ndigits(x, base = 2) for s in 1:n if tgt[s] == 0 for x in cols[s]), " bits")
        push!(ops, Op(tgt, cols, L))
    end
    return Structure(O, idx, border, nfd, ops), G, LM
end

"M_x v (exact)"
function apply(op::Op, v::QV)
    n = length(v.num)
    out = [big(0) for _ in 1:n]
    L = op.L
    Lone = isone(L)
    for s in 1:n
        a = v.num[s]
        iszero(a) && continue
        t = op.tgt[s]
        if t > 0
            Lone ? Base.GMP.MPZ.add!(out[t], a) : addmul!(out[t], a, L)
        else
            col = op.cols[s]
            @inbounds for k in 1:n
                iszero(col[k]) || addmul!(out[k], a, col[k])
            end
        end
    end
    normalize!(QV(out, v.den * L))
end

"phi(p * v) = p(M) v for a polynomial p (Dict Mono => integer or rational), Horner in variable hv,
 powers of the other two variables applied to v cached"
function apply_poly(S::Structure, p, v::QV; hv = 0)
    n = length(S.O)
    q = intpoly(Dict(k => Rational{BigInt}(c) for (k, c) in p))
    if hv == 0
        hv = argmax(i -> maximum(k[i] for k in keys(q)), 1:3)
    end
    o1, o2 = [i for i in 1:3 if i != hv]
    cache = Dict{Tuple{Int,Int},QV}((0, 0) => v)
    function pw(a1, a2)
        haskey(cache, (a1, a2)) && return cache[(a1, a2)]
        r = a2 > 0 ? apply(S.ops[o2], pw(a1, a2 - 1)) : apply(S.ops[o1], pw(a1 - 1, 0))
        cache[(a1, a2)] = r
        return r
    end
    dmax = maximum(k[hv] for k in keys(q))
    acc = zeroqv(n)
    for j in dmax:-1:0
        if j < dmax
            acc = apply(S.ops[hv], acc)
        end
        cs = BigInt[big(1)]; vs = QV[acc]
        for (k, c) in q
            k[hv] == j || continue
            push!(cs, c); push!(vs, pw(k[o1], k[o2]))
        end
        acc = lincomb(cs, vs, n)
    end
    return acc
end

"phi(e(b) v), e given by ascending integer coefficients, Horner in b"
function apply_univ_b(S::Structure, e::Vector{BigInt}, v::QV; log = nothing)
    n = length(S.O)
    acc = lincomb([e[end]], [v], n)
    for k in length(e)-1:-1:1
        acc = lincomb([big(1), e[k]], [apply(S.ops[3], acc), v], n)
        if log !== nothing && k % 10 == 0
            log("   Horner step ", length(e) - k, ": max bits ", maxbits(acc), ", den bits ",
                ndigits(acc.den, base = 2))
        end
    end
    acc
end

end # module
