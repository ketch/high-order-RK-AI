# Basic exact checks of the definitions (checker B).
#  1. reflection: span of the eight forms at w, transposed, equals the span at 1-w (exact, symbolic w)
#  2. the prefix invariant I = Res(F,B)/(Res(D,E)^3 J4^15) restricted to random lines is a polynomial
#     of degree exactly 69 (mod a prime)  -- validates our transcription of the circuit
using Nemo
include(joinpath(@__DIR__, "defs.jl"))

C = central_forms()
# --- 1. reflection, with w an indeterminate over QQ
Qw, W = polynomial_ring(QQ, "w")
Kw = fraction_field(Qw)
toK(x) = Kw(QQ(numerator(x), denominator(x)))
function formvecs(wv, transpose)
    rows = []
    for (A0, A1) in C
        M = [Kw(A0[i, j]) + wv * Kw(A1[i, j]) for i in 1:5, j in 1:5]
        transpose && (M = permutedims(M))
        push!(rows, vec(M))
    end
    rows
end
r1 = formvecs(Kw(W), false)
r2 = formvecs(1 - Kw(W), true)
MS = matrix_space(Kw, 16, 25)
Mall = MS(vcat([permutedims(r) for r in r1]..., [permutedims(r) for r in r2]...))
M1 = matrix_space(Kw, 8, 25)(vcat([permutedims(r) for r in r1]...))
println("[X] rank of forms(w): ", rank(M1), "; rank of forms(w) together with transposed forms(1-w): ", rank(Mall))

# --- 2. polynomiality and degree of I along random lines mod p
p = 1000000007
Fp = Nemo.Native.GF(p)
convp(x) = Fp(numerator(x)) * inv(Fp(denominator(x)))
using Random
rng = MersenneTwister(2026)
for trial in 1:3
    S0 = [Fp(rand(rng, 1:10^6)) for _ in 1:7]
    S1 = [Fp(rand(rng, 1:10^6)) for _ in 1:7]
    xs = Fp.(1:160)
    vals = typeof(Fp(0))[]
    for x in xs
        S = [S0[i] + x * S1[i] for i in 1:7]
        RFB, RDE, J4, lens = prefix_parts(S, convp, det_field)
        push!(vals, RFB * inv(RDE^3 * J4^15))
    end
    R, X = polynomial_ring(Fp, "x")
    P = interpolate(R, xs[1:100], vals[1:100])
    ok = all(P(xs[k]) == vals[k] for k in 101:160)
    println("[M] trial $trial: I along a random line: interpolated degree ", degree(P), " consistent on 60 extra points: ", ok)
end
# homogeneity degree 69 check
S0 = [Fp(rand(rng, 1:10^6)) for _ in 1:7]
lam = Fp(12345)
a = prefix_parts(S0, convp, det_field); b = prefix_parts(lam .* S0, convp, det_field)
Ia = a[1] * inv(a[2]^3 * a[3]^15); Ib = b[1] * inv(b[2]^3 * b[3]^15)
println("[M] I(lam S) == lam^69 I(S): ", Ib == lam^69 * Ia)
