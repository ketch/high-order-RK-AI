# Global scale numerator/denominator from the 11x12 Sylvester-type matrix (six shifts of P, five of Q),
# c = -det(M without column c^1)/det(M without column c^0); content removal; then the sextic-fibre test
# with the guard G = T(T-1)(T-D) A C_T^2 (round5.md), computed with my own A.
include(joinpath(@__DIR__, "common.jl"))
datadir = ARGS[1]
s_, beta_, n_ = ialpha_source()
Rc_, c_, P_, Q_ = scale_polys(s_, beta_, n_)
Pc = clear_poly(P_); Qc = clear_poly(Q_)
M = zero_matrix(QQR, 11, 12)
for i in 0:5, k in 0:6; M[i+1, i+k+1] = Pc[k+1]; end
for i in 0:4, k in 0:7; M[6+i+1, i+k+1] = Qc[k+1]; end
dropcol(k) = M[:, [j for j in 1:12 if j != k]]
t0 = time()
Braw = det(dropcol(1)); Araw = -det(dropcol(2))
println("raw dets in ", round(time() - t0, digits = 1), " s; bidegrees A (", degree(Araw, 1), ",", degree(Araw, 2), "), B (", degree(Braw, 1), ",", degree(Braw, 2), ")"); flush(stdout)
g = gcd(Araw, Braw)
println("common content factors: ", [(string(h), e) for (h, e) in factor(g)]); flush(stdout)
A = divexact(Araw, g); B = divexact(Braw, g)
println("after removal: A (", degree(A, 1), ",", degree(A, 2), "), B (", degree(B, 1), ",", degree(B, 2), ")"); flush(stdout)
# check c = A/B is a root of P and Q modulo C on a rational fibre (sanity): at D=2 in Q[T]/C(2,T)
const Cterms = [(parse(Int, a), parse(Int, b), parse(BigInt, v)) for (a, b, v) in split.(readlines(joinpath(datadir, "C_checked.txt")))]
cert = [parse.(BigInt, split(l)) for l in readlines(joinpath(datadir, "identity.txt"))]
const Uco = cert[2:19]
Qx, X = polynomial_ring(QQ, :D)
q6 = Qx(QQ.([200, -470, 321, 20, -39, -60, 36]))
K, d = number_field(q6, "d")
KT, T = polynomial_ring(K, :T)
evalK(co::Vector{BigInt}, d) = (r = zero(parent(d)); for k in length(co):-1:1; r = r * d + co[k]; end; r)
devalK(co::Vector{BigInt}, d) = (r = zero(parent(d)); for k in length(co):-1:2; r = r * d + (k - 1) * co[k]; end; r)
Cco = [zero(K) for _ in 0:18]; CDco = [zero(K) for _ in 0:18]
for (i, j, v) in Cterms
    Cco[j+1] += v * d^i
    i > 0 && (CDco[j+1] += i * v * d^(i - 1))
end
C = KT(Cco); CD = KT(CDco); CT = derivative(C)
U = KT([evalK(Uco[j+1], d) for j in 0:17]); UD = KT([devalK(Uco[j+1], d) for j in 0:17])
J = CT * UD - CD * derivative(U)
toKT(x) = evaluate(x, [KT(d), T])
AK = toKT(A); BK = toKT(B)
# sanity: P(A/B) * B^6 = 0 mod C
PB = sum(toKT(Pc[k+1]) * AK^k * BK^(6 - k) for k in 0:6)
println("sextic fibre: B^6 P(A/B) mod C == 0: ", iszero(rem(PB, C))); flush(stdout)
G = T * (T - 1) * (T - d) * AK * CT^2
println("sextic fibre: G U mod C == 0: ", iszero(rem(G * U, C)), "; G J mod C == 0: ", iszero(rem(G * J, C))); flush(stdout)
G1 = T * (T - 1) * (T - d) * AK * CT
println("with one power of C_T: G' U mod C == 0: ", iszero(rem(G1 * U, C)), "; G' J mod C == 0: ", iszero(rem(G1 * J, C)))
println("done")
