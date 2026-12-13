# Own A2 central determinant D(w,s) (end_checks/README.md "An order-40 curve for the independent A2 join"):
# nine bilinear forms in (f, g) (8 central forms from central_forms.json, built by ../central.py, + a ninth form
# L + s N with own random integer arrays), all 126 5x5 minors in g as quintics in f, coefficient matrix D (126 x 126)
# over QQ[w, s].
using Nemo, JSON, Random

const RW, (wv, sv) = polynomial_ring(QQ, ["w", "s"])
const RF, fv = polynomial_ring(RW, ["f1", "f2", "f3", "f4", "f5"])

parseq(c) = QQ(parse(BigInt, split(c, "/")[1]), length(split(c, "/")) > 1 ? parse(BigInt, split(c, "/")[2]) : BigInt(1))

function load_forms(path)
    A = JSON.parsefile(path)
    E = Array{typeof(wv)}(undef, 8, 5, 5)   # E[r, i, j]: coefficient of f_i g_j in form r
    for r in 1:8, i in 1:5, j in 1:5
        E[r, i, j] = sum(parseq(c) * wv^(k - 1) for (k, c) in enumerate(A[r][i][j]); init = zero(RW))
    end
    E
end

function ninth_arrays(seed)
    rng = MersenneTwister(seed)
    L = [rand(rng, -9:9) for i in 1:5, j in 1:5]
    N = [rand(rng, -9:9) for i in 1:5, j in 1:5]
    L, N
end

const SUB5 = sort([[i for i in 1:9 if (m >> (i - 1)) & 1 == 1] for m in 0:511 if count_ones(m) == 5])
function monos(d)
    out = Vector{Vector{Int}}()
    for a in 0:d, b in 0:d-a, c in 0:d-a-b, e in 0:d-a-b-c
        push!(out, [a, b, c, e, d - a - b - c - e])
    end
    out
end
const MON5 = monos(5)

# 9 x 5 matrix over RF; rows 1..8 central, row 9 = L + s N
function A9(E, L, N)
    M = Matrix{typeof(fv[1])}(undef, 9, 5)
    for j in 1:5
        for r in 1:8
            M[r, j] = sum(E[r, i, j] * fv[i] for i in 1:5)
        end
        M[9, j] = sum((RW(L[i, j]) + sv * N[i, j]) * fv[i] for i in 1:5)
    end
    M
end

function det_laplace(M)
    n = size(M, 1)
    n == 1 && return M[1, 1]
    tot = zero(M[1, 1])
    for j in 1:n
        iszero(M[1, j]) && continue
        sub = M[2:n, [k for k in 1:n if k != j]]
        t = M[1, j] * det_laplace(sub)
        tot += isodd(j) ? t : -t
    end
    tot
end

# D[row, col] in RW: row = 5-subset of the nine forms, col = quintic monomial of f
function build_D(E, L, N)
    M = A9(E, L, N)
    D = Matrix{typeof(wv)}(undef, 126, 126)
    for (a, S) in enumerate(SUB5)
        d = det_laplace(M[S, :])
        for (b, e) in enumerate(MON5)
            D[a, b] = coeff(d, e)
        end
    end
    D
end

# evaluate an RW element at (w0, s0) in a ring K
evalRW(p, w0, s0) = evaluate(p, [w0, s0])
