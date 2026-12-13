# Q22: finite fibres of the A2 central incidence over w != 0, 1, and the s-polynomial at rational w.
# (1) D_L(w) = D(w, 0), D_N(w) (ninth row N alone): exact lower bounds on ord_{w=0}, ord_{w=1} of det by constant
#     kernel chains over QQ; det mod p by evaluation at 351 points + interpolation; gcd mod p.
# (2) P(w0, s) = det D(w0, s) exactly over QQ at rational w0 (71 values of s, interpolation), factored over QQ.
include("central.jl")

const RQw, wq = polynomial_ring(QQ, "w")
const RQs, sq = polynomial_ring(QQ, "s")

toQw(p) = evaluate(p, [wq, zero(RQw)])                     # RW element without s -> QQ[w]
scoef(p, k) = sum((coeff(p, i) * wq^exponent_vector(p, i)[1] for i in 1:length(p) if exponent_vector(p, i)[2] == k); init = zero(RQw))

# constant kernel chain of a square matrix M(w) over QQ[w] at w0: returns the list of kernel dimensions
function kernel_chain(M::Matrix, w0)
    n = size(M, 1)
    dmax = maximum(degree(M[a, b]) for a in 1:n, b in 1:n)
    # coefficient matrices in powers of (w - w0)
    C = [zero_matrix(QQ, n, n) for _ in 0:dmax]
    for a in 1:n, b in 1:n
        p = evaluate(M[a, b], wq + w0)
        for k in 0:degree(p)
            C[k+1][a, b] = coeff(p, k)
        end
    end
    dims = Int[]
    while true
        r, R = rref(C[1])
        piv = Int[]; i = 1
        for j in 1:n
            if i <= r && !iszero(R[i, j]) && all(iszero(R[i, jj]) for jj in 1:j-1)
                push!(piv, j); i += 1
            end
        end
        free = [j for j in 1:n if !(j in piv)]
        isempty(free) && break
        # kernel vectors with 1 at their own free coordinate
        V = zero_matrix(QQ, n, length(free))
        for (t, fj) in enumerate(free)
            V[fj, t] = 1
            for (ii, pj) in enumerate(piv)
                V[pj, t] = -R[ii, fj]
            end
        end
        @assert iszero(C[1] * V)
        push!(dims, length(free))
        for k in 1:length(C)
            CV = C[k] * V
            for (t, fj) in enumerate(free), a in 1:n
                C[k][a, fj] = CV[a, t]
            end
        end
        for fj in free, a in 1:n            # divide the replaced columns by (w - w0)
            @assert iszero(C[1][a, fj])
            for k in 1:length(C)-1
                C[k][a, fj] = C[k+1][a, fj]
            end
            C[end][a, fj] = 0
        end
    end
    dims
end

function det_modp(M::Matrix, p, npts)
    F = GF(p)
    Fx, x = polynomial_ring(F, "x")
    n = size(M, 1)
    xs = [F(i) for i in 2:npts+1]
    ys = similar(xs)
    for (t, x0) in enumerate(xs)
        A = zero_matrix(F, n, n)
        for a in 1:n, b in 1:n
            c = M[a, b]
            A[a, b] = sum((F(numerator(coeff(c, k))) * inv(F(denominator(coeff(c, k)))) * x0^k for k in 0:degree(c)); init = zero(F))
        end
        ys[t] = det(A)
    end
    interpolate(Fx, xs, ys)
end

function main()
    E = load_forms(ARGS[1])
    L, N = ninth_arrays(20261213)
    println("ninth form arrays (seed 20261213): L = ", L, " N = ", N)
    D = build_D(E, L, N)
    n = 126
    DL = [toQw(D[a, b]) for a in 1:n, b in 1:n]
    DN = [any(degree(D[a, bb], 2) > 0 for bb in 1:n) ? scoef(D[a, b], 1) : toQw(D[a, b]) for a in 1:n, b in 1:n]
    srows = count(a -> any(degree(D[a, bb], 2) > 0 for bb in 1:n), 1:n)
    println("rows containing s: ", srows)
    # degree bound: each of the five w-dependent central forms occurs in C(8,4) = 70 of the 126 rows
    rowdeg(M) = [maximum(degree(M[a, b]) for b in 1:n) for a in 1:n]
    println("sum of row w-degrees: D_L ", sum(rowdeg(DL)), ", D_N ", sum(rowdeg(DN)))
    for (name, M) in (("D_L", DL), ("D_N", DN))
        for w0 in (0, 1)
            dims = kernel_chain(M, QQ(w0))
            println(name, " at w0 = ", w0, ": constant kernel chain ", dims, ", order of det >= ", sum(dims))
            flush(stdout)
        end
    end
    for p in (1000003, 2147483647)
        PL = det_modp(DL, p, 351)
        PN = det_modp(DN, p, 351)
        Fx = parent(PL); x = gen(Fx)
        G = gcd(PL, PN)
        fl = factor(G)
        println("p = ", p, ": deg det D_L = ", degree(PL), ", deg det D_N = ", degree(PN),
                ", gcd = ", [(string(k), e) for (k, e) in fl])
        flush(stdout)
    end
    # P(w0, s) exactly
    for w0 in (QQ(3, 7), QQ(2, 3))
        xs = [QQ(i) for i in 0:71]
        ys = QQFieldElem[]
        for s0 in xs
            A = matrix(QQ, [evaluate(D[a, b], [w0, s0]) for a in 1:n, b in 1:n])
            push!(ys, det(A))
        end
        P = interpolate(RQs, xs[1:71], ys[1:71])
        @assert evaluate(P, xs[72]) == ys[72]
        fl = factor(P)
        println("w0 = ", w0, ": deg_s P = ", degree(P), "; factors (degree, multiplicity): ",
                sort([(degree(k), e) for (k, e) in fl]))
        for (k, e) in fl
            degree(k) == 1 && println("   linear root s = ", -coeff(k, 0) // coeff(k, 1), " multiplicity ", e)
        end
        flush(stdout)
    end
end
main()
