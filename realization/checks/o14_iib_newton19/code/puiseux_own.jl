# Own Newton-Puiseux expansions of the plane curve C(k, X) at a centre, with exact arithmetic over number fields
# (rational parametrizations in the manner of Duval: t = zeta^v pi^q, y = pi^m (zeta^u + y1), u q - v m = 1),
# precision tracked with LS series (series.jl). Not derived from any other check's code.
#
# A polynomial in y over K((t)) is stored as PP: coefficients c[i+1] of y^i for i < length(c), and a tail bound:
# every omitted term (y-degree >= length(c)) has t-valuation >= tail.

mutable struct PP{F}
    c::Vector{LS{F}}
    tail::Int
end

function lowerhull(pts)   # pts: (x, y) sorted by x; lower convex hull
    h = Tuple{Int,Int}[]
    for p in pts
        while length(h) >= 2
            (x1, y1), (x2, y2) = h[end-1], h[end]
            # remove h[end] if it lies on or above the segment h[end-1] -> p
            if (y2 - y1) * (p[1] - x1) >= (p[2] - y1) * (x2 - x1)
                pop!(h)
            else
                break
            end
        end
        push!(h, p)
    end
    h
end

# edges with negative slope ending at the first coefficient of least valuation (roots with positive valuation)
function pos_edges(P::PP)
    vals = [valLS(x) for x in P.c]
    @assert vals[1] !== nothing "p_0 not known (y = 0 is a root or precision too low)"
    known = [(j - 1, vals[j]) for j in eachindex(vals) if vals[j] !== nothing]
    vmin = minimum(v for (_, v) in known)
    B = first(j for (j, v) in known if v == vmin)
    @assert B < length(P.c) "B beyond the stored coefficients"
    pts = [(j, v) for (j, v) in known if j <= B]
    # unknown coefficients (j <= B) must lie above the hull: checked after computing the hull
    h = lowerhull(pts)
    for j in 0:B
        if vals[j+1] === nothing
            # O(t^prec): require prec above the hull at j
            pr = P.c[j+1].prec
            for i in 1:length(h)-1
                (x1, y1), (x2, y2) = h[i], h[i+1]
                if x1 <= j <= x2
                    @assert pr * (x2 - x1) > y1 * (x2 - x1) + (y2 - y1) * (j - x1) "unknown coefficient at the hull"
                end
            end
        end
    end
    edges = []
    for i in 1:length(h)-1
        (j0, v0), (j1, v1) = h[i], h[i+1]
        dv = v0 - v1; dj = j1 - j0
        g = gcd(dv, dj)
        m, q = dv ÷ g, dj ÷ g          # slope: v(y) = m/q
        N = q * v0 + m * j0
        push!(edges, (j0 = j0, j1 = j1, m = m, q = q, N = N))
    end
    edges, B, vmin
end

# edge polynomial in z = y^q / t^m (coefficients: leading coefficients of the points on the edge)
function edge_poly(K, P::PP, e)
    Kz, z = polynomial_ring(K, "z")
    deg = (e.j1 - e.j0) ÷ e.q
    cs = [zero(K) for _ in 0:deg]
    for i in 0:deg
        j = e.j0 + i * e.q
        x = P.c[j+1]
        vx = valLS(x)
        if vx !== nothing && e.q * vx + e.m * j == e.N
            cs[i+1] = x.c[1]
        end
    end
    Kz(cs)
end

# squarefree decomposition over K: list of (factor, multiplicity)
function sqfree(f)
    out = []
    i = 1
    g = gcd(f, derivative(f))
    w = divexact(f, g)
    while degree(w) > 0
        y = gcd(w, g)
        z = divexact(w, y)
        degree(z) > 0 && push!(out, (z, i))
        i += 1
        w = y
        g = divexact(g, y)
    end
    out
end

# map a series to a bigger field
mapLS(x::LS, phi, K2) = LS(x.val, typeof(zero(K2))[phi(a) for a in x.c], x.prec, zero(K2))
# substitute t = alpha * pi^q into a series in t
function substLS(x::LS{F}, alpha, q) where {F}
    isempty(x.c) && return LS{F}(q * x.prec, F[], q * x.prec, x.zr)
    n = length(x.c)
    out = fill(x.zr, (n - 1) * q + 1)
    ap = alpha^x.val
    for i in 1:n
        out[(i-1)*q+1] = x.c[i] * ap
        ap *= alpha
    end
    LS(q * x.val, out, q * x.prec, x.zr)
end

# one Newton-polygon step: returns the transformed polynomial (in pi) for edge e and root zeta of the edge poly
function transform(K, P::PP, e, zeta)
    m, q, N = e.m, e.q, e.N
    # integers u, v with u q - v m = 1
    g, s1, t1 = gcdx(q, m)
    @assert g == 1
    u, v = s1, -t1
    q == 1 && ((u, v) = (1, 0))
    @assert u * q - v * m == 1
    alpha = zeta^v            # t = alpha * pi^q
    beta = zeta^u             # y = pi^m (beta + y1)
    L = length(P.c)
    Zs = zeroLS(K)
    newc = [Zs for _ in 1:L]
    bpow = [one(K)]; for i in 1:L; push!(bpow, bpow[end] * beta); end
    w0 = q * P.tail + m * L - N
    for j in 0:L-1
        pj = substLS(P.c[j+1], alpha, q)
        pj = shiftLS(pj, m * j - N)
        # [o14_iib_newton19] cap at w0 already here (the results below are capped at w = w0 anyway, and truncation
        # commutes with the sums and scalar multiples): same output, less work
        pj = LS(pj.val, pj.c, min(pj.prec, w0), pj.zr)  # normalize (drop coefficients beyond TRUNC and w0)
        isempty(pj.c) && pj.prec >= TRUNC[] && continue
        # (beta + y1)^j = sum_i binom(j,i) beta^(j-i) y1^i
        isempty(pj.c) && pj.prec >= w0 && continue
        for i in j:-1:0
            cf = K(binomial(big(j), big(i))) * bpow[j-i+1]
            newc[i+1] = newc[i+1] + cf * pj
        end
    end
    w = q * P.tail + m * L - N
    for i in 1:L
        x = newc[i]
        if x.prec > w
            newc[i] = LS(x.val, x.c, w, x.zr)
        end
    end
    PP(newc, w), alpha, beta, u, v
end

const SKIPPED = []   # (path, field degree, sheets over Q) of edge factors not followed (SKIPDEG)

struct Branch
    K::Any
    tc::Any      # t = tc * pi^e
    e::Int
    y::Any       # y(pi) series
    path::String
    emb::Any     # embedding of the centre field into K
end

# all branches with y -> 0; A, Bc: y_orig = A + Bc * y_cur; tc, e: t_orig = tc * pi^e
# [o14_iib_newton19 changes] ONLYIDX: follow only the depth-0 factors with these indices (comma-separated; the others
# are listed as SKIPPED with their sheet counts); YTRUNC: after each step, keep the y-degrees < mult + YTRUNC and move
# the dropped coefficients into the tail bound; NODELOG: print one progress line per node.
const T0 = Ref(time())
const IDX0 = Ref(0)
function truncPP(P::PP, Lnew)
    Lnew >= length(P.c) && return P
    tl = P.tail
    for j in Lnew+1:length(P.c)
        x = P.c[j]
        v = valLS(x) === nothing ? x.prec : x.val     # the true coefficient has valuation >= v
        tl = min(tl, v)
    end
    PP(P.c[1:Lnew], tl)
end
# ONLYPREFIX (e.g. "3.2"): follow only the nodes whose id (factor indices along the path, e.g. "3.2.1") is compatible
# with the prefix; the others are listed as SKIPPED with their sheet counts. Ids are printed in NODE and BRANCH lines.
compat(nid, pref) = isempty(pref) || startswith(nid * ".", pref * ".") || startswith(pref * ".", nid * ".")
function branches(K, P::PP, A, Bc, tc, e, path, out; depth = 0, emb = x -> x, id = "")
    @assert depth < 40
    edges, B, vmin = pos_edges(P)
    pref = get(ENV, "ONLYPREFIX", "")
    cnt = 0
    onlyidx = [parse(Int, x) for x in split(get(ENV, "ONLYIDX", ""), ",", keepempty = false)]
    ytrunc = parse(Int, get(ENV, "YTRUNC", "0"))
    for ed in edges
        Φ = edge_poly(K, P, ed)
        for (fsq, mult) in sqfree(Φ)
            for f in factor_over(K, fsq)
                skipdeg = parse(Int, get(ENV, "SKIPDEG", "1000"))
                dK = K === QQ ? 1 : degree(K)
                onlydeg = parse(Int, get(ENV, "ONLYDEG", "0"))
                if depth == 0 && onlydeg > 0 && dK * degree(f) != onlydeg
                    continue
                end
                cnt += 1
                nid = isempty(id) ? "$cnt" : "$id.$cnt"
                if !compat(nid, pref)
                    push!(SKIPPED, (path * " $(ed.m)/$(ed.q)d$(degree(f))m$(mult) [$nid not in ONLYPREFIX]", dK * degree(f), mult * ed.q * e * degree(f) * dK))
                    continue
                end
                if depth == 0
                    IDX0[] += 1
                    println("DEPTH0 index $(IDX0[]) edge $(ed.m)/$(ed.q) factor degree $(degree(f)) mult $mult sheets $(mult * ed.q * e * degree(f) * dK) factor ", f)
                    flush(stdout)
                    if !isempty(onlyidx) && !(IDX0[] in onlyidx)
                        push!(SKIPPED, (path * " $(ed.m)/$(ed.q)d$(degree(f))m$(mult) [ONLYIDX]", dK * degree(f), mult * ed.q * e * degree(f) * dK))
                        continue
                    end
                end
                if dK * degree(f) > skipdeg
                    push!(SKIPPED, (path * " $(ed.m)/$(ed.q)d$(degree(f))m$(mult)", dK * degree(f), mult * ed.q * e * degree(f) * dK))
                    continue
                end
                K2, phi, zeta = adjoin_root(K, f)
                # map everything to K2
                P2 = K2 === K ? P : PP([mapLS(x, phi, K2) for x in P.c], P.tail)
                A2 = K2 === K ? A : mapLS(A, phi, K2)
                B2 = K2 === K ? Bc : mapLS(Bc, phi, K2)
                tc2 = K2 === K ? tc : phi(tc)
                emb2 = K2 === K ? emb : (x -> phi(emb(x)))
                Pn, alpha, beta, u, v = transform(K2, P2, ed, zeta)
                if ytrunc > 0 && mult > 1
                    # keep y-degrees < mult + ytrunc * qmax * pm, where pm = the largest finite precision among the
                    # coefficients of y^0..y^mult and qmax = the largest denominator of the next slopes; then the tail
                    # cap of the next step, >= L' - mult, is >= q' * pm >= the cap from the precision of y^0
                    e2, _, _ = pos_edges(Pn)
                    qmax = maximum(x.q for x in e2)
                    pm = maximum((Pn.c[i].prec for i in 1:mult+1 if Pn.c[i].prec < 10^5); init = -1)
                    pm > 0 && (Pn = truncPP(Pn, mult + ytrunc * qmax * pm))
                end
                if get(ENV, "NODELOG", "0") == "1"
                    println("NODE [$nid] depth $depth path$(path) $(ed.m)/$(ed.q)d$(degree(f))m$(mult) field degree $(K2 === QQ ? 1 : degree(K2)) L $(length(Pn.c)) tail $(Pn.tail) t $(round(time() - T0[], digits = 1)) s")
                    flush(stdout)
                end
                # update substitutions
                An = substLS(A2, alpha, ed.q) + substLS(B2, alpha, ed.q) * monoLS(K2, ed.m, beta)
                Bn = substLS(B2, alpha, ed.q) * monoLS(K2, ed.m)
                tcn = tc2 * alpha^e
                en = e * ed.q
                pth = path * " $(ed.m)/$(ed.q)d$(degree(f))m$(mult)"
                mult == 1 && (pth = pth * " [$nid]")
                if mult == 1
                    # simple root: p_0 has positive valuation and p_1 is a unit
                    @assert valLS(Pn.c[2]) == 0 "simple root expected"
                    # [o14_iib_newton19] BRTRUNC: compute the root only modulo pi^BRTRUNC (precision is tracked, so a
                    # too small value gives unknown orders later, never wrong ones)
                    brt = parse(Int, get(ENV, "BRTRUNC", "0"))
                    if brt > 0
                        Pn = PP([LS(x.val, x.c, min(x.prec, brt), x.zr) for x in Pn.c], min(Pn.tail, brt))
                    end
                    r = simple_root_ls(K2, Pn)
                    push!(out, Branch(K2, tcn, en, An + Bn * r, pth, emb2))
                else
                    branches(K2, Pn, An, Bn, tcn, en, pth, out; depth = depth + 1, emb = emb2, id = nid)
                end
            end
        end
    end
    out
end

function simple_root_ls(K, P::PP)
    # Newton iteration with doubling working precision. The iterate is kept as an exact polynomial; at the end the
    # residual P(y) is computed with full precision tracking: if P(y) = O(pi^w) and P'(y) is a unit, the root r
    # satisfies r = y + O(pi^w) (Hensel), and y is returned with absolute precision w.
    target = TRUNC[]
    trunc_in = TRUNC[]
    brt = parse(Int, get(ENV, "BRTRUNC", "0"))
    brt > 0 && (target = min(target, brt))
    # [o14_iib_newton19] the root y has v(y) = v(p_0) >= 1 (p_1 a unit, all coefficients integral), so the terms
    # p_i y^i with i >= Lk are O(pi^(Lk v(p_0))): drop them and record that bound in the tail
    v1 = valLS(P.c[1])
    if v1 !== nothing && v1 >= 1
        Lk = cld(target, v1) + 1
        if Lk < length(P.c)
            for x in P.c[Lk+1:end]
                @assert (valLS(x) === nothing ? x.prec : x.val) >= 0 "non-integral coefficient"
            end
            P = PP(P.c[1:Lk], min(P.tail, Lk * v1))
        end
    end
    exact(x) = LS(x.val, x.c, typemax(Int) ÷ 4, x.zr)
    y = zeroLS(K)
    evalP(y) = begin
        val = P.c[end]; dv = zeroLS(K)
        for i in length(P.c)-1:-1:1
            dv = dv * y + val
            val = val * y + P.c[i]
        end
        val = val + LS{typeof(zero(K))}(P.tail, typeof(zero(K))[], P.tail, zero(K))
        val, dv
    end
    pr = 1
    try
        while true
            pr = min(2pr, target)
            TRUNC[] = pr
            val, dv = evalP(y)
            y = exact(y - val / dv)
            pr == target && break
        end
        TRUNC[] = target
        for it in 1:6
            val, dv = evalP(y)
            if iszeroLS(val)
                @assert valLS(dv) == 0 "derivative not a unit"
                return LS(y.val, y.c, val.prec, y.zr)
            end
            y = exact(y - val / dv)
        end
        error("Newton iteration did not converge")
    finally
        TRUNC[] = trunc_in
    end
end

# all roots in K((pi)) (no ramification, no extension) of a polynomial with series coefficients (exact up to the
# series precision); returns a vector of (root, multiplicity-in-residue) for simple roots only; multiple residue
# roots are refined recursively.
function full_edges(vals)
    known = [(j - 1, vals[j]) for j in eachindex(vals) if vals[j] !== nothing]
    h = lowerhull(known)
    edges = []
    for i in 1:length(h)-1
        (j0, v0), (j1, v1) = h[i], h[i+1]
        dv = v0 - v1; dj = j1 - j0
        g = gcd(dv, dj)
        m, q = dv ÷ g, dj ÷ g
        push!(edges, (j0 = j0, j1 = j1, m = m, q = q, N = q * v0 + m * j0))
    end
    edges
end
function lroots(K, coeffs::Vector; depth = 0, posonly = false, tail = 10^6)
    out = []
    P = PP([x for x in coeffs], tail)
    vals = [valLS(x) for x in P.c]
    if posonly
        edges, _, _ = pos_edges(P)
    else
        while vals[end] === nothing
            pop!(vals); pop!(P.c)
        end
        edges = full_edges(vals)
    end
    for ed in edges
        ed.q == 1 || continue                        # ramified: not in K((pi))
        Φ = edge_poly(K, P, ed)
        for (fsq, mult) in sqfree(Φ)
            for f in factor_over(K, fsq)
                degree(f) == 1 || continue          # needs an extension: not in K((pi))
                zeta = -coeff(f, 0) // coeff(f, 1)
                Pn, alpha, beta, u, v = transform(K, P, ed, zeta)
                @assert isone(alpha)
                if mult == 1
                    r = simple_root_ls(K, Pn)
                    push!(out, monoLS(K, ed.m, beta) + monoLS(K, ed.m) * r)
                else
                    for r in lroots(K, Pn.c; depth = depth + 1, posonly = true, tail = Pn.tail)
                        push!(out, monoLS(K, ed.m, beta) + monoLS(K, ed.m) * r)
                    end
                end
            end
        end
    end
    out
end
