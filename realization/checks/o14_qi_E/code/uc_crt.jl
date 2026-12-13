# u_c = det Syl_b(W, r; 21, 258), r = det Syl_Y(D, R1; 3, 18), an element of Z[c] in both Y-charts.
# Mode "bound": the Hadamard-type bound H >= max |coefficient of u_c| (l1 norms are submultiplicative):
#   ||r||_1 <= ||D||_1^18 ||R1||_1^3,   ||u_c||_1 <= ||W||_1^258 ||r||_1^21.
# Mode "primes A B": for the primes number A..B above 2^61, compute u_c mod q with FLINT (after checking that
#   the formal degrees are the actual degrees mod q) and print the top degree and the coefficient of c^7396.
include("parse.jl")
const V = ["Y", "c", "b"]
R, (Y, c, b) = polynomial_ring(ZZ, V; internal_ordering=:degrevlex)
P = read_b1(R, "../in/b1_polys.txt", V)
W, D = P["W"], P["Ds"]
R1 = to_poly(R, read("../in/R1_Q.txt", String), V)
l1(f) = sum(abs(BigInt(cc)) for cc in coefficients(f))
if ARGS[1] == "bound"
    lr = 18 * log2(BigFloat(l1(D))) + 3 * log2(BigFloat(l1(R1)))
    lu = 258 * log2(BigFloat(l1(W))) + 21 * lr
    println("log2 ||W||_1 = ", Float64(log2(BigFloat(l1(W)))), ", log2 ||D||_1 = ", Float64(log2(BigFloat(l1(D)))),
            ", log2 ||R1||_1 = ", Float64(log2(BigFloat(l1(R1)))))
    println("log2 H <= ", Float64(lu), "  (so primes above 2^61 with product > 2H: ", ceil(Int, (lu + 1) / 61), ")")
else
  function run_primes(A, B)
    q = ZZ(2)^61
    qs = ZZRingElem[]
    for i in 1:B
        q = next_prime(q + 1)
        i >= A && push!(qs, q)
    end
    for (i, qq) in zip(A:B, qs)
        Fq = Native.GF(qq)
        Rq, _ = polynomial_ring(Fq, V; internal_ordering=:degrevlex)
        red(f) = map_coefficients(x -> Fq(x), f; parent=Rq)
        Wq, Dq, R1q = red(W), red(D), red(R1)
        ok = degree(Dq, 1) == 3 && degree(R1q, 1) == 18 && degree(Wq, 3) == 21
        rq = resultant(Dq, R1q, 1)
        ok &= degree(rq, 3) == 258
        uq = resultant(Wq, rq, 3)
        top = degree(uq, 2)
        c7396 = coeff(uq, [0, 7396, 0])
        println(i, " ", qq, " degrees_ok=", ok, " deg_c=", top, " coeff7396=", c7396)
        flush(stdout)
    end
  end
  run_primes(parse(Int, ARGS[2]), parse(Int, ARGS[3]))
end
