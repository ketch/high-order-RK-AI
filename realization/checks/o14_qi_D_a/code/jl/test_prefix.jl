# Controls for the eight-opening prefix test (branch2.jl).
# Positive: v = h(c,Y,X) for planted nodes satisfies the planted opening (I-alpha, I-beta, II-beta; F2 with an
# "other" polynomial adjusted so that B(J^2 h, J other) = 0, and F4), so the planted opening must NOT be excluded.
# Negative: random v must be excluded by all eight.
include("branch2.jl")
using Random
rng = MersenneTwister(7)
p = 1009
F = GF(p)
function planted_h(F, op, lev, c, Y, X)
    o = one(F); z = zero(F)
    q = op == :I ? pmul(pmul([z, z, o], [-c, o]), [-c, o]) : pmul(pmul(pmul([z, o], [-c, o]), [-c, 2 * o]), [-Y, o])
    h = lev == :a ? Jint(q, F) : pmul([-X, o], q)
    padto(h, 6)[2:6]
end
for trial in 1:3
    c, Y, X = F(rand(rng, 2:p-1)), F(rand(rng, 2:p-1)), F(rand(rng, 2:p-1))
    for (op, lev) in ((:I, :a), (:I, :b), (:II, :b))
        v = planted_h(F, op, lev, c, Y, X)
        # other: adjust the first coefficient so that B(J^2 h, J other) = 0 (h = v here)
        other = [F(rand(rng, 1:p-1)) for _ in 1:5]
        gs, S = opening_system(F, v, other, op, lev, :F2)
        ex(o) = begin
            J2h = Jint(Jint(vcat([zero(F)], v), F), F); Jo = Jint(vcat([zero(F)], o), F)
            sum(J2h[i+1] * Jo[j+1] * redQ(F, Bm(i, j)) for i in 0:length(J2h)-1, j in 0:length(Jo)-1)
        end
        e0 = ex(other); e1 = ex(other .+ [one(F), zero(F), zero(F), zero(F), zero(F)]) - e0
        other[1] -= e0 * inv(e1)
        @assert iszero(ex(other))
        res = prefix_test(F, v, other)
        println("planted ", (op, lev), " nodes ", (c, Y, X), ": ",
                join([string(o, ":", ok ? "excl" : "NOT") for (o, ok, D) in res], " "))
    end
    v = [F(rand(rng, 0:p-1)) for _ in 1:5]
    other = [F(rand(rng, 0:p-1)) for _ in 1:5]
    res = prefix_test(F, v, other)
    println("random v: ", join([string(o, ":", ok ? "excl" : "NOT", D) for (o, ok, D) in res], " "))
end
# extension field
Fx, x = polynomial_ring(F, "x")
P = x^2 - F(11)
is_irreducible(P) || (P = x^2 - F(13))
K, a = finite_field(P, "a")
v = [K(3) + a, K(5), a, K(7) * a + 1, K(2)]
other = [K(1), a, K(2), K(3), a + 1]
res = prefix_test(K, v, other)
println("random v over F_p^2: ", join([string(o, ":", ok ? "excl" : "NOT", D) for (o, ok, D) in res], " "))
