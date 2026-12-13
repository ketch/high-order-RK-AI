# Q21 (check D_b): the hyperplane degree of the residual A2 central curve, order 14 / 24 stages.
#
# Built from the definitions only (cgpt/order14-24/README.md Section 6; interior/README.md "Branch 3";
# interior/last_pair/README.md "A2. The two hyperplane degrees"); no cgpt code read for this file.
#
#   B(x^i, x'^j) = i! j! / (i+j+1)!,  J x^i = x^(i+1)/(i+1),  f = sum f_i x^i, g = sum g_j x'^j (i, j = 1..5).
#   Eight central forms  B(Op_l f, g),  Op_l f in
#     (x-w) f, (x-w) x f, (x-w) J f, (x-w) x^2 f, (x-w) x J f, J^2 f, x J^2 f, J^3 f.
#   Row l: a_l(f)_j = B(Op_l f, x'^j), linear in f, degree <= 1 in w (forms 1-5), 0 (forms 6-8).
#   For a 4-subset S of the forms and k = 1..5: Delta_k^S(f) = det of the 4x4 matrix (a_l(f)_j), l in S, j != k.
#   M(w,h)[S, m] = coefficient of the quartic monomial m in sum_k (-1)^(k+1) h_k Delta_k^S(f)
#     = coefficient of m in det [h ; a_S(f)] (5x5, first row h).
#   [P] If (w,f,g) satisfies the eight forms and h.g = 0 with g != 0, every det [h ; a_S(f)] vanishes, so the
#   vector of quartic monomials of f (nonzero) is in the kernel of M(w,h): det M(w,h) = 0.
#
# Outputs: degree checks, kernel chains at w = 0 and w = 1 (exact, over Q, for all h at once),
# the exact determinant for two hyperplanes (interpolation at 181 integer nodes), a planted control.
#   julia --project=env q21_hyper.jl
using Nemo
combinations(v, k) = k == 0 ? [Int[]] : (isempty(v) ? Vector{Int}[] : vcat([[v[1]; c] for c in combinations(v[2:end], k - 1)], combinations(v[2:end], k)))
import JSON

const R, (w, f1, f2, f3, f4, f5) = polynomial_ring(QQ, ["w", "f1", "f2", "f3", "f4", "f5"])
const FV = [f1, f2, f3, f4, f5]
Bm(i, j) = QQ(factorial(ZZ(i)) * factorial(ZZ(j)), factorial(ZZ(i + j + 1)))

# univariate polynomials in x with coefficients in R: Dict exponent => coefficient
const XP = Dict{Int,typeof(w)}
xadd(p::XP, q::XP) = (r = copy(p); for (e, c) in q; r[e] = get(r, e, zero(R)) + c; end; r)
xmulx(p::XP) = XP(e + 1 => c for (e, c) in p)
xscale(p::XP, s) = XP(e => s * c for (e, c) in p)
xJ(p::XP) = XP(e + 1 => c * QQ(1, e + 1) for (e, c) in p)
xL(p::XP) = xadd(xmulx(p), xscale(p, -w))      # (x - w) p

const OPS = [p -> xL(p), p -> xL(xmulx(p)), p -> xL(xJ(p)), p -> xL(xmulx(xmulx(p))), p -> xL(xmulx(xJ(p))),
             p -> xJ(xJ(p)), p -> xmulx(xJ(xJ(p))), p -> xJ(xJ(xJ(p)))]
const WDEP = [true, true, true, true, true, false, false, false]

# bilinear coefficient matrices A_l[i,j] = B(Op_l x^i, x'^j) in Q[w] (as elements of R)
function forms()
    A = [Matrix{typeof(w)}(undef, 5, 5) for _ in 1:8]
    for l in 1:8, i in 1:5
        op = OPS[l](XP(i => one(R)))
        for j in 1:5
            A[l][i, j] = sum((c * Bm(e, j) for (e, c) in op); init=zero(R))
        end
    end
    A
end

monos4() = [e for e in Iterators.product(0:4, 0:4, 0:4, 0:4, 0:4) if sum(e) == 4] |> x -> sort(collect(x); rev=true)

function hypermatrices(A; side=:g)
    # side = :g: hyperplane in g, kernel = quartic monomials of f (rows a_l(f)_j = sum_i f_i A_l[i,j]);
    # side = :f: hyperplane in f, kernel = quartic monomials of g (the variables FV then stand for g_1..g_5)
    rows = side == :g ? [[sum(FV[i] * A[l][i, j] for i in 1:5) for j in 1:5] for l in 1:8] :
                        [[sum(FV[j] * A[l][i, j] for j in 1:5) for i in 1:5] for l in 1:8]
    subsets = collect(combinations(1:8, 4))
    mons = monos4(); midx = Dict(m => n for (n, m) in enumerate(mons))
    Qw, s = polynomial_ring(QQ, "w")
    MK = [[zero(Qw) for _ in 1:70, _ in 1:70] for _ in 1:5]
    for (r, S) in enumerate(subsets), k in 1:5
        cols = [j for j in 1:5 if j != k]
        D = det(matrix(R, [rows[l][j] for l in S, j in cols]))
        sg = isodd(k + 1) ? -1 : 1
        for (c, e) in zip(coefficients(D), exponent_vectors(D))
            m = Tuple(e[2:6]); @assert sum(m) == 4
            MK[k][r, midx[m]] += sg * c * s^e[1]
        end
    end
    return MK, subsets, Qw
end

function rowdegree_check(MK, subsets)
    ok = true
    for (r, S) in enumerate(subsets)
        bound = count(l -> WDEP[l], S)
        d = maximum(degree(MK[k][r, c]) for k in 1:5, c in 1:70)
        d > bound && (ok = false; println("row $S has w-degree $d > $bound"))
    end
    println("[X] every row S of M(w,h) has w-degree <= #(w-dependent forms in S): $ok; sum of the bounds = ",
            sum(count(l -> WDEP[l], S) for S in subsets))
    ok
end

# coefficient matrices of M(w0 + s) in s: A_i (350 x 70), i = 0..4 (rows: block k, then subset)
function taylor_blocks(MK, w0, Qw)
    dmax = maximum(degree(MK[k][r, c]) for k in 1:5, r in 1:70, c in 1:70)
    s = gen(Qw)
    blocks = [zero_matrix(QQ, 350, 70) for _ in 0:dmax]
    for k in 1:5, r in 1:70, c in 1:70
        p = MK[k][r, c]
        iszero(p) && continue
        ps = compose(p, s + w0; inner=:second)
        for i in 0:degree(ps)
            blocks[i+1][(k-1)*70+r, c] = coeff(ps, i)
        end
    end
    blocks
end

# kernel chain: repeatedly take the common right kernel of the constant block, change columns by a constant
# invertible matrix, divide those columns by s. Returns the list of kernel dimensions (sum = guaranteed order of
# det(sum_k h_k M_k(w0+s)) at s = 0, for every h).
function kernel_chain(blocks0; verbose=true)
    blocks = [deepcopy(b) for b in blocks0]
    n = ncols(blocks[1]); dims = Int[]
    while true
        d, K = nullspace(blocks[1])          # columns of K: basis of the right kernel
        d == 0 && break
        # reduced echelon form of K^T: pivot coordinates p_1..p_d with K'[p_i, j] = delta_ij
        Kt = transpose(K); rk, Kt = rref(Kt); @assert rk == d
        piv = [findfirst(j -> !iszero(Kt[i, j]), 1:n) for i in 1:d]
        T = identity_matrix(QQ, n)
        for (i, p) in enumerate(piv), r in 1:n
            T[r, p] = Kt[i, r]
        end
        @assert !iszero(det(T))
        blocks = [b * T for b in blocks]
        # the pivot columns of the constant block are now zero; divide them by s
        for p in piv
            @assert all(iszero(blocks[1][r, p]) for r in 1:nrows(blocks[1]))
            for i in 1:length(blocks)-1, r in 1:nrows(blocks[1])
                blocks[i][r, p] = blocks[i+1][r, p]
            end
            for r in 1:nrows(blocks[1])
                blocks[end][r, p] = zero(QQ)
            end
        end
        push!(dims, d)
        verbose && println("    kernel dimension $d"); flush(stdout)
        length(dims) > 200 && error("chain does not terminate")
    end
    dims
end

function hmatrix(MK, h, w0)
    Mq = zero_matrix(QQ, 70, 70)
    for k in 1:5, r in 1:70, c in 1:70
        iszero(MK[k][r, c]) || (Mq[r, c] += h[k] * evaluate(MK[k][r, c], QQ(w0)))
    end
    Mq
end

function exact_det(MK, h, Qw; npts=181)
    xs = [QQ(i) for i in 0:npts-1]
    ys = [det(hmatrix(MK, h, x)) for x in xs]
    P = interpolate(Qw, xs[1:176], ys[1:176])     # degree bound 175
    ok = all(evaluate(P, xs[i]) == ys[i] for i in 177:npts)
    return P, ok
end

function ordat(P, a)
    s = gen(parent(P)); o = 0; Q = P
    while !iszero(Q) && iszero(evaluate(Q, QQ(a)))
        Q = divexact(Q, s - a); o += 1
    end
    o, Q
end

function planted_control()
    # blocks A_k(s) = P_k * D(s) * T0 with D = diag(s^e): the chain must give sum(e) (and kernel dims as computed)
    e = [3, 2, 2, 1, 0, 0]
    n = length(e)
    Qw, s = polynomial_ring(QQ, "s")
    T0 = matrix(QQ, [rand(-3:3) + (i == j ? 7 : 0) for i in 1:n, j in 1:n])
    Ps = [matrix(QQ, [rand(-5:5) for i in 1:n, j in 1:n]) for _ in 1:3]
    blocks = [zero_matrix(QQ, 3n, n) for _ in 0:3]
    for (k, P) in enumerate(Ps), i in 1:n, j in 1:n
        # (P D T0)[i,j] = sum_m P[i,m] s^e_m T0[m,j]
        for m in 1:n
            blocks[e[m]+1][(k-1)*n+i, j] += P[i, m] * T0[m, j]
        end
    end
    dims = kernel_chain(blocks; verbose=false)
    println("[X] planted control: exponents $e (sum $(sum(e))), chain dims $dims (sum $(sum(dims)))")
    @assert sum(dims) == sum(e)
end

function main()
    t0 = time()
    A = forms()
    # comparison with the team's independent central forms (o14_a2_quartic_b2/central.json), if present
    if isfile("central.json")
        cj = JSON.parsefile("central.json")["forms"]
        for l in 1:8
            ratios = Set{Any}()
            for i in 1:5, j in 1:5
                tj = sum(QQ(cj[l][i][j][e+1]) * w^e for e in 0:2)
                if iszero(A[l][i, j]) || iszero(tj)
                    @assert iszero(A[l][i, j]) && iszero(tj)
                else
                    push!(ratios, divexact(tj, A[l][i, j]))
                end
            end
            println("form $l: ratio to central.json form $l: ", collect(ratios))
        end
    end
    MK, subsets, Qw = hypermatrices(A)
    println("matrices built in $(round(time()-t0; digits=1)) s"); flush(stdout)
    rowdegree_check(MK, subsets)
    planted_control()
    for w0 in (0, 1)
        println("kernel chain at w = $w0:")
        dims = kernel_chain(taylor_blocks(MK, w0, Qw))
        println("[X] w = $w0: kernel dimensions $dims, guaranteed order of det M(w,h) for every h: $(sum(dims))")
        flush(stdout)
    end
    quots = []
    for h in ([1, 3, -4, 7, 13], [2, -5, 1, 3, 4], [1, 0, 0, 0, 0])
        P, ok = exact_det(MK, h, Qw)
        o0, P1 = ordat(P, 0); o1, P2 = ordat(P1, 1)
        println("[X] h = $h: det M(w,h) has degree $(degree(P)) (bound 175; 5 extra nodes consistent: $ok); ",
                "order $o0 at w = 0, $o1 at w = 1; quotient degree $(degree(P2)), quotient(0) != 0: $(!iszero(evaluate(P2, QQ(0)))), quotient(1) != 0: $(!iszero(evaluate(P2, QQ(1))))")
        if iszero(P)
            println("    (identically zero: this hyperplane contains a constant section)")
        else
            fl = factor(P2)
            println("    factorization of the quotient over Q: ", sort([(degree(g), e) for (g, e) in fl]))
            push!(quots, P2)
        end
        flush(stdout)
    end
    g12 = gcd(quots[1], quots[2])
    println("[X] gcd of the two quotients (h = [1,3,-4,7,13], [2,-5,1,3,4]): degree $(degree(g12))")
    # the f-side (hyperplane in f, kernel = quartic monomials of g)
    MKf, _, _ = hypermatrices(A; side=:f)
    for w0 in (0, 1)
        dims = kernel_chain(taylor_blocks(MKf, w0, Qw); verbose=false)
        println("[X] f-side, w = $w0: kernel dimensions $dims, guaranteed order $(sum(dims))")
    end
    qf = []
    for h in ([1, 3, -4, 7, 13], [2, -5, 1, 3, 4])
        P, ok = exact_det(MKf, h, Qw)
        o0, P1 = ordat(P, 0); o1, P2 = ordat(P1, 1)
        Pg, _ = exact_det(MK, h, Qw)
        s = gen(Qw)
        refl = compose(Pg, 1 - s; inner=:second)
        println("[X] f-side h = $h: degree $(degree(P)) (extra nodes ok: $ok), orders $o0 at 0, $o1 at 1, quotient degree $(degree(P2)); ",
                "equals the g-side determinant at 1-w up to a constant: ", iszero(P * leading_coefficient(refl) - refl * leading_coefficient(P)))
        push!(qf, P2)
    end
    println("[X] gcd of the two f-side quotients: degree $(degree(gcd(qf[1], qf[2])))")
    println("total time $(round(time()-t0; digits=1)) s")
end
main()
