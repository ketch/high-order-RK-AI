# Common definitions for check B of the shortened branch-2 argument (order 14, 24 stages).
# Own code. Reads only the data file interior/end_checks/remaining.json (regular chart: curve, shape).
using Nemo, JSON

const R2, (KA, XB) = polynomial_ring(QQ, ["k", "x"])   # k = opening ratio a, x = b

function parse_poly(s::AbstractString, R, vars)
    # turn rationals p/q into exact Julia rationals, then evaluate with Nemo variables bound to a, b
    s2 = replace(s, r"(\d+)/(\d+)" => s"(big(\1)//big(\2))")
    s2 = replace(s2, r"(?<![\w)])(\d{10,})" => s"big\"\1\"")
    ex = Meta.parse(s2)
    f = @eval (a, b) -> $ex
    return R(Base.invokelatest(f, vars...))
end

function load_regular(path)
    d = JSON.parsefile(path)
    r = d["regular"]
    C = parse_poly(r["curve"], R2, (KA, XB))
    v = [parse_poly(s, R2, (KA, XB)) for s in r["shape"]]
    nz = [parse_poly(s, R2, (KA, XB)) for s in r["nonzero"]]
    return C, v, nz
end

# ---- universal objects in free shape variables w1..w5 ----
const RW, W = polynomial_ring(QQ, ["w$i" for i in 1:5])

# coefficient rows t^1..t^7 of the six columns [f, t f, t^2 f, J f, t J f, J^2 f], f = sum w_i t^i
function q2matrix(w)
    R = parent(w[1])
    M = zero_matrix(R, 7, 6)
    for i in 1:5
        M[i, 1] += w[i]                       # f
        M[i+1, 2] += w[i]                     # t f
        M[i+2, 3] += w[i]                     # t^2 f
        M[i+1, 4] += w[i] * QQ(1, i + 1)      # J f
        M[i+2, 5] += w[i] * QQ(1, i + 1)      # t J f
        M[i+2, 6] += w[i] * QQ(1, (i + 1) * (i + 2))  # J^2 f
    end
    return M
end

const KVEC = [1, -27, 225, -825, 1485, -1287, 429]

# signed maximal minors M_j (row j deleted, sign (-1)^(j-1)), j = 1..7; m_i = M_{i+1}
function cofactors(w)
    M = q2matrix(w)
    R = parent(w[1])
    out = elem_type(R)[]
    for j in 1:7
        rows = [i for i in 1:7 if i != j]
        S = M[rows, :]
        push!(out, (-1)^(j - 1) * det(S))
    end
    return out
end

# check that K is the end polynomial: B(K, t^j) = 0, j = 1..6, B(t^i,t^j) = i! j!/(i+j+1)!
function check_K()
    B(i, j) = QQ(factorial(big(i)) * factorial(big(j)), factorial(big(i + j + 1)))
    for j in 1:6
        s = sum(KVEC[i] * B(i, j) for i in 1:7)
        @assert s == 0
    end
    return true
end

# universal binary sextic discriminant in coefficients a0..a6 (increasing degree), via resultant
function sextic_disc()
    RA, a = polynomial_ring(QQ, ["a$i" for i in 0:6])
    Rc, c = polynomial_ring(RA, "c")
    P = sum(a[i+1] * c^i for i in 0:6)
    d = resultant(P, derivative(P))   # = (-1)^15 a6 * disc
    dd = divexact(d, a[7])
    return RA, a, -dd
end
