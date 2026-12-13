# Truncated power series in s over K = Q(theta) (or Q), packed by Kronecker substitution into one
# rational polynomial: s^i theta^j <-> z^(L i + j), L = 2n - 1, n = [K:Q]. Products use FLINT's
# fmpq_poly_mullow, then each s-coefficient is reduced modulo the defining polynomial of theta.
using Nemo
struct KCtx
    K; n::Int; L::Int; m; Qz
end
function kctx(K)
    Qz, _ = polynomial_ring(QQ, "z"; cached = false)
    if K isa QQField
        return KCtx(K, 1, 1, nothing, Qz)
    end
    n = degree(K)
    KCtx(K, n, 2n - 1, parent(defining_polynomial(K))(defining_polynomial(K)), Qz)
end
elrep(ctx, c) = ctx.n == 1 ? [QQ(c)] : (p = qrep(c); [coeff(p, j) for j in 0:ctx.n-1])
function kpack(ctx, P)            # P: polynomial in s over K
    d = degree(P); d < 0 && return zero(ctx.Qz)
    cs = [zero(QQ) for _ in 1:(ctx.L * d + ctx.n)]
    for i in 0:d
        c = coeff(P, i); iszero(c) && continue
        r = elrep(ctx, c)
        for j in 0:ctx.n-1; cs[ctx.L*i+j+1] = r[j+1]; end
    end
    ctx.Qz(cs)
end
kconst(ctx, c) = (r = elrep(ctx, c); ctx.Qz(r))
function kreduce(ctx, c, P)       # reduce theta-chunks of c (length <= L*P) modulo m
    ctx.n == 1 && return truncate(c, P)
    L, n = ctx.L, ctx.n
    d = degree(c); d < 0 && return c
    nchunks = min(div(d, L) + 1, P)
    cs = [zero(QQ) for _ in 1:(L * (nchunks - 1) + n)]
    Qt = parent(ctx.m)
    for i in 0:nchunks-1
        ch = Qt([coeff(c, L*i + j) for j in 0:L-1])
        iszero(ch) && continue
        r = degree(ch) >= n ? rem(ch, ctx.m) : ch
        for j in 0:n-1; cs[L*i+j+1] = coeff(r, j); end
    end
    ctx.Qz(cs)
end
kmul(ctx, a, b, P) = kreduce(ctx, mullow(a, b, ctx.L * P), P)
ktrunc(ctx, a, P) = truncate(a, ctx.L * (P - 1) + ctx.n)
function kchunk(ctx, a, i)        # s^i coefficient as an element of K
    ctx.n == 1 && return coeff(a, i)
    ctx.K(parent(ctx.m)([coeff(a, ctx.L * i + j) for j in 0:ctx.n-1]))
end
function kord(ctx, a)             # s-order (typemax if zero)
    iszero(a) && return typemax(Int)
    i = 0; while iszero(coeff(a, i)); i += 1; end
    div(i, ctx.L)
end
function kshift(ctx, a, w)        # a / s^w, asserting divisibility
    w == 0 && return a
    @assert kord(ctx, a) >= w
    ctx.Qz([coeff(a, i) for i in ctx.L*w:degree(a)])
end
function kinv(ctx, a, P)          # inverse of a unit series mod s^P
    c0 = kchunk(ctx, a, 0); @assert !iszero(c0)
    x = kconst(ctx, inv(c0)); prec = 1
    two = kconst(ctx, ctx.K(2))
    while prec < P
        prec = min(2prec, P)
        x = kmul(ctx, x, two - kmul(ctx, a, x, prec), prec)
    end
    x
end
