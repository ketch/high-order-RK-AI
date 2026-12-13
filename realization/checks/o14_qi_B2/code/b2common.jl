# Task B2: shared helpers (include after branchseries.jl and setup10.jl).
# Our polynomials (check B of rounds 8/10: build() in setup10.jl), evaluation at Laurent series, the round-10
# determinant h = det[U, M, lU, lM, HU, HM] (U_j = c^(j-1) n_j with our primitive n_j), and the six scalar rows.
B = build()
coefD(p, i) = (q = zero(RR); for (cf, ex) in zip(coefficients(p), exponent_vectors(p)); ex[3] == i && (q += cf * kk^ex[1] * XX^ex[2]); end; q)
E3poly = divexact(coefD(B.E, 3), B.gE)     # B.E carries its D-content gE = k X delta / 6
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
lead_ok(x) = x !== nothing && !isempty(x.c) && !iszero(x.c[1])

# The six scalar rows (round-7 README, derived independently in our round-7 check; rederived as rho_j in setup10.jl):
#   n_0 = theta = sum_j w0_j c^j n_j,  r_0 = c T Jf(1) + (s-2) theta + (1 - cT) f_1/56,
#   r_j = j T n_{j-1} + (s-2-j) n_j (j >= 1),  rho_j = j D r_{j-1} - (j+1) r_j - beta n_j (j = 1..6).
# Generic over any commutative ring; n = Dict 1..6 (any common normalization: the rows are linear in n).
const MDATA = moment_data()
function rows6(n, D, T, s, be, c)
    R = parent(D)
    _, _, w0, wJ, wf1 = MDATA
    q(x) = R isa PSRing ? psconst(R, x) : (R isa DualRing ? Dual(R.base(x), zero(R.base), R) : R(x))
    cp = [c^j for j in 1:6]
    th = sum(q(w0[j]) * cp[j] * n[j] for j in 1:6)
    J1 = sum(q(wJ[j]) * cp[j] * n[j] for j in 1:6)
    f1 = sum(q(wf1[j]) * cp[j] * n[j] for j in 1:6)
    nn = Dict{Int,typeof(D)}(0 => th); for j in 1:6; nn[j] = n[j]; end
    r = Dict{Int,typeof(D)}(0 => c * T * J1 + (s - 2) * th + (1 - c * T) * f1 * q(QQ(1, 56)))
    for j in 1:6; r[j] = j * T * nn[j-1] + (s - 2 - j) * nn[j]; end
    [j * D * r[j-1] - (j + 1) * r[j] - be * nn[j] for j in 1:6]
end
