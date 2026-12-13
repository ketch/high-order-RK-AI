# Positive control with one opening test dropped: in an F2 chart, omit the second-integral (tail) determinant.
# The flag still fixes the shape f* = B_0 h - A_0 q at every (a,b), so the shapes form a two-parameter family and
# the A2 one-end conditions (scale, node identity, division) should have solutions modulo a small prime.
# For every (a,b) in F_p^2 with the chart guards nonzero, run the fiber check; report the points where it returns a
# candidate (c,w), and the value of the omitted tail determinant there (negative control: it must be nonzero
# unless the point also lies on a tail component).
#   julia control_droptail.jl datadir chart p
include("common.jl")
dir = ARGS[1]; ci = parse(Int, ARGS[2]); p = parse(Int, ARGS[3])
ch = load_chart(dir, ci, "F2")
K = GF(p)
nsol = 0
for ai in 0:p-1, bi in 0:p-1
    global nsol
    a0 = K(ai); b0 = K(bi)
    any(iszero(evalQP(g, a0, b0)) for g in ch.guard) && continue
    f = shape_flag(ch, a0, b0, 1)
    all(iszero, f) && continue
    iszero(f[1]) && continue; iszero(f[5]) && continue
    res = fiber_check(f)
    res[1] == :candidates || continue
    # tail determinant det[Q(f), J^2 q]
    qv = [evalQP(x, a0, b0) for x in ch.q]
    Q = Qmat(f); T = zero_matrix(K, 7, 7)
    for i in 1:7, j in 1:6
        T[i, j] = Q[i, j]
    end
    for j in 1:5
        T[j+2, 7] = qv[j] * inv(K((j + 1) * (j + 2)))
    end
    nsol += 1
    println("chart $ci F2, p=$p, (a,b)=($ai,$bi): fiber check ", res[1], " ", res[2], "; omitted tail determinant = ", det(T))
end
println("solutions with the tail test dropped: $nsol")
