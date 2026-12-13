# Check B, round 8: exact Newton-Puiseux expansion of the moving curve C(k, X) = 0 at a base point (own code).
# Local table G[a+1, b+1] = coefficient of t^a W^b, known for a < S (precision S). At an edge of slope n/e
# (lowest terms) with root z of the edge polynomial phi(y) = sum_q G[v_b0 - q n, b0 + q e] y^q (y = W^e / t^n),
# substitute t = z^(-j) v^e, W = z^((1 - j n)/e) v^n (1 + W1) with j n = 1 mod e, divide by v^M,
# M = e v_b0 + n b0; the new precision is e S - M. Only the edge root z is adjoined; the e choices of v differ by
# e-th roots of unity and give the same branch. A node whose polygon ends at (1, 0) is a single smooth branch.
using Nemo
const Qx, xq = polynomial_ring(QQ, "x")
const PRUNEDEG = Ref(parse(Int, get(ENV, "PRUNEDEG", "1000")))
const PRUNED = []
const SCAP = Ref(parse(Int, get(ENV, "SCAP", "70")))   # cap on the precision carried to a child node (truncation is always valid)

# ---- number fields ----
nfpoly(u) = (K = parent(u); sum(coeff(u, i) * xq^i for i in 0:degree(K)-1))
function qfield()
    K, a = number_field(xq - 1, "q1"); K
end
# extension of K by the roots of phi (in K[y]); returns [(L, emb, z, mult)]
function yun(f)
    out = Tuple{typeof(f),Int}[]
    g = gcd(f, derivative(f)); w = divexact(f, g); i = 1
    while degree(w) > 0
        y = gcd(w, g); z = divexact(w, y)
        degree(z) > 0 && push!(out, (z, i))
        w = y; g = divexact(g, y); i += 1
    end
    out
end
function extend(K, phi)
    res = []
    if degree(K) == 1
        pq = Qx([coeff(coeff(phi, i), 0) for i in 0:degree(phi)])
        for (h, mu) in factor(pq)
            degree(h) == 0 && continue
            if degree(h) == 1
                push!(res, (K, u -> u, K(-coeff(h, 0) // coeff(h, 1)), mu))
            else
                L, b = number_field(h, "b$(degree(h))")
                push!(res, (L, u -> L(coeff(u, 0)), b, mu))
            end
        end
        return res
    end
    for (psi, mu) in yun(phi * inv(leading_coefficient(phi)))
        if degree(K) == 1
            pq = Qx([coeff(coeff(psi, i), 0) for i in 0:degree(psi)])
            for (h, m2) in factor(pq)
                degree(h) == 0 && continue
                m2 == 1 || error("not squarefree")
                if degree(h) == 1
                    L = K; z = K(-coeff(h, 0) // coeff(h, 1)); emb = u -> u
                else
                    L, b = number_field(h, "b$(degree(h))"); z = b
                    emb = u -> L(coeff(u, 0))
                end
                push!(res, (L, emb, z, mu))
            end
        else
            mK = defining_polynomial(K)
            Qw, w = polynomial_ring(QQ, "w"); Rwx, X = polynomial_ring(Qw, "X")
            cps = [nfpoly(coeff(psi, i)) for i in 0:degree(psi)]
            liftx(p) = sum(Qw(coeff(p, i)) * X^i for i in 0:degree(p); init = zero(Rwx))
            done = false
            for s in [0, 1, -1, 2, -2, 3, -3, 5, 7]
                Psi = sum(liftx(cps[i+1]) * (Rwx(w) - s * X)^i for i in 0:degree(psi))
                N = resultant(liftx(mK), Psi)
                degree(gcd(N, derivative(N))) == 0 || continue
                for (h, m2) in factor(N)
                    degree(h) == 0 && continue
                    L, b = number_field(h, "b$(degree(h))")
                    Ly, Y = polynomial_ring(L, "Y")
                    toL(p) = sum(L(coeff(p, i)) * Y^i for i in 0:degree(p); init = zero(Ly))
                    PsiL = sum(toL(cps[i+1]) * (b - s * Y)^i for i in 0:degree(psi))
                    G = gcd(toL(mK), PsiL)
                    degree(G) == 1 || error("gcd degree $(degree(G))")
                    al = -coeff(G, 0) // coeff(G, 1)
                    z = b - s * al
                    emb = let al = al, L = L
                        u -> evaluate(nfpoly(u), al)
                    end
                    push!(res, (L, emb, z, mu))
                end
                done = true; break
            end
            done || error("no separating s")
        end
    end
    res
end

# ---- tree ----
struct Step
    n::Int; e::Int; al; be      # t_prev = al v^e, W_prev = be v^n (1 + W)
end
mutable struct Node
    L; G::Matrix; S::Int; path::Vector{Step}; desc::String; img::Vector   # img: carried elements (k*, X*)
end
vorders(G, S) = [begin
    a = findfirst(!iszero, G[:, b]); a === nothing ? typemax(Int) : a - 1
end for b in 1:size(G, 2)]

function mapnode(nd::Node, L2, emb)
    G2 = map(emb, nd.G)
    path2 = [Step(s.n, s.e, emb(s.al), emb(s.be)) for s in nd.path]
    Node(L2, G2, nd.S, path2, nd.desc, [x === :inf ? x : emb(x) for x in nd.img])
end

function expand(root::Node; maxdepth = 30, log = stdout)
    leaves = Node[]; stack = [root]
    while !isempty(stack)
        nd = pop!(stack)
        G = nd.G; S = nd.S
        v = vorders(G, S)
        m = findfirst(==(0), v)
        m === nothing && error("no unit coefficient at t^0 within the table ($(nd.desc))")
        m -= 1                       # W-multiplicity of the root W = 0 at t = 0
        m == 0 && continue           # no branch with W -> 0
        if m == 1
            v[1] < S || error("W = 0 is a solution to the precision ($(nd.desc)); raise S")
            push!(leaves, nd); continue
        end
        v[1] < S || error("column 0 vanishes to precision S=$S at a node with m=$m ($(nd.desc)); raise S")
        # lower convex hull from (0, v0) to (m, 0)
        pts = [(b, v[b+1]) for b in 0:m if v[b+1] < typemax(Int)]
        hull = [pts[1]]
        for p in pts[2:end]
            while length(hull) >= 2
                (b1, v1), (b2, v2) = hull[end-1], hull[end]
                # remove (b2,v2) if it is on or above segment (b1,v1)-(p)
                if (v2 - v1) * (p[1] - b1) >= (p[2] - v1) * (b2 - b1)
                    pop!(hull)
                else
                    break
                end
            end
            push!(hull, p)
        end
        for q in 1:length(hull)-1
            (b0, v0), (b1, v1) = hull[q], hull[q+1]
            g = gcd(v0 - v1, b1 - b0); n = (v0 - v1) ÷ g; e = (b1 - b0) ÷ g
            Ly, Y = polynomial_ring(nd.L, "Y")
            phi = sum(G[v0 - qq * n + 1, b0 + qq * e + 1] * Y^qq for qq in 0:(b1-b0)÷e)
            M = e * v0 + n * b0
            S1 = min(e * S - M, SCAP[])
            S1 > 0 || error("precision exhausted")
            for (L2, emb, z, mu) in extend(nd.L, phi)
                if degree(L2) > PRUNEDEG[]
                    Ecum = prod(s.e for s in nd.path; init = 1) * e
                    println(log, "  pruned: ", nd.desc, " $n/$(e)d$(degree(L2))m$(mu)  (field degree above $(PRUNEDEG[])): sheets per base root ",
                            mu * Ecum * degree(L2), " / base degree")
                    push!(PRUNED, (nd.desc * " $n/$(e)d$(degree(L2))m$(mu)", mu * Ecum * degree(L2)))
                    continue
                end
                nd2 = mapnode(nd, L2, emb)
                j = e == 1 ? 0 : invmod(n, e)
                al = z^(-j); be = z^((1 - j * n) ÷ e)
                # substitution
                Wmax = size(G, 2) - 1
                # rows (W-degrees b) that can contribute below S1: e a + n b - M < S1 with a >= v_b
                newcols = 0
                for b in 0:Wmax
                    v[b+1] == typemax(Int) && continue
                    e * v[b+1] + n * b - M < S1 && (newcols = max(newcols, b))
                end
                G1 = [zero(L2) for _ in 1:S1, _ in 0:newcols]
                bepow = [be^b for b in 0:newcols]; alpow = [al^a for a in 0:S-1]
                for b in 0:newcols, a in 0:S-1
                    c = nd2.G[a+1, b+1]
                    iszero(c) && continue
                    w = e * a + n * b - M
                    w < 0 && error("negative weight")
                    w >= S1 && continue
                    cc = c * alpow[a+1] * bepow[b+1]
                    for l in 0:b
                        G1[w+1, l+1] += ZZ(binomial(big(b), l)) * cc
                    end
                end
                desc = nd.desc * " $n/$(e)d$(degree(L2))m$(mu)"
                println(log, "  edge ", desc, " S1=$S1 cols=$(newcols+1)"); flush(log)
                push!(stack, Node(L2, G1, S1, [nd2.path; Step(n, e, al, be)], desc, nd2.img))
            end
        end
    end
    leaves
end

# ---- power series over a field (vectors, index = order + 1, truncated at length N) ----
psmul(a, b, N) = (c = [zero(parent(a[1])) for _ in 1:N]; for i in 1:min(N, length(a)), j in 1:min(N - i + 1, length(b)); c[i+j-1] += a[i] * b[j]; end; c)
function psinv(a, N)
    iszero(a[1]) && error("psinv: zero constant term")
    b = [zero(parent(a[1])) for _ in 1:N]; ia = inv(a[1]); b[1] = ia
    for i in 2:N
        s = zero(parent(a[1]))
        for j in 2:min(i, length(a)); s += a[j] * b[i-j+1]; end
        b[i] = -ia * s
    end
    b
end
# leaf: solve G(t, W) = 0, W(0) = 0, W in L[[t]] modulo t^N (N <= S), by fixed-point Newton
function leafW(nd::Node, N)
    G = nd.G; L = nd.L; N = min(N, nd.S)
    W = [zero(L) for _ in 1:N]
    for it in 1:64
        # evaluate G and G_W at W
        Gv = [zero(L) for _ in 1:N]; Gd = [zero(L) for _ in 1:N]
        Wp = [one(L); [zero(L) for _ in 2:N]]
        for b in 0:size(G, 2)-1
            col = G[1:min(N, size(G, 1)), b+1]
            term = psmul(col, Wp, N)
            Gv .+= term
            if b < size(G, 2) - 1
                colp = G[1:min(N, size(G, 1)), b+2] .* (b + 1)
                Gd .+= psmul(colp, Wp, N)
            end
            Wp = psmul(Wp, W, N)
        end
        all(iszero, Gv) && return W
        W = W .- psmul(Gv, psinv(Gd, N), N)
    end
    error("leafW: no convergence")
end

# roots in K of phi in K[y] (exact): Q-factorization for K = Q, otherwise the norm method
function roots_in(K, phi)
    out = typeof(zero(K))[]
    for (psi, mu) in yun(phi * inv(leading_coefficient(phi)))
        if degree(K) == 1
            pq = Qx([coeff(coeff(psi, i), 0) for i in 0:degree(psi)])
            for (h, m2) in factor(pq)
                degree(h) == 1 && push!(out, K(-coeff(h, 0) // coeff(h, 1)))
            end
        else
            mK = defining_polynomial(K); a = gen(K)
            Qw, w = polynomial_ring(QQ, "w"); Rwx, X = polynomial_ring(Qw, "X")
            cps = [nfpoly(coeff(psi, i)) for i in 0:degree(psi)]
            liftx(p) = sum(Qw(coeff(p, i)) * X^i for i in 0:degree(p); init = zero(Rwx))
            ok = false
            for s in [0, 1, -1, 2, -2, 3, -3, 5, 7]
                Psi = sum(liftx(cps[i+1]) * (Rwx(w) - s * X)^i for i in 0:degree(psi))
                N = resultant(liftx(mK), Psi)
                degree(gcd(N, derivative(N))) == 0 || continue
                Ky, y = polynomial_ring(K, "y")
                for (h, m2) in factor(N)
                    degree(h) == degree(K) || continue
                    hy = sum(K(coeff(h, i)) * (y + s * a)^i for i in 0:degree(h))
                    G = gcd(sum(coeff(psi, i) * y^i for i in 0:degree(psi)), hy)
                    degree(G) == 1 || error("roots_in: gcd degree $(degree(G))")
                    push!(out, -coeff(G, 0) // coeff(G, 1))
                end
                ok = true; break
            end
            ok || error("roots_in: no separating s")
        end
    end
    out
end
