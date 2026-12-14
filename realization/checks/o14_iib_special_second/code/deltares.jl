# Exact resultant N(X) = Res_k(C, Delta) up to a constant: Delta = k*phi(X) - psi(X) is linear in k, so
# N(X) = phi(X)^420 * C(psi/phi, X). Squarefree decomposition over Q; prints degrees per multiplicity and the
# factors of small degree (the pure centres of the recurrence groups Bpure, Cpure are among them).
using Nemo
include("loadC.jl")
Cm = Cmat(readC(ARGS[1]), :Xmajor)
Qx, x = polynomial_ring(QQ, "X")
phi = 6x^2 - 15x + 10
psi = 4x^3 - 9x^2 + 5x
# coefficient polynomials in X: c_i(X) = sum_j C_ij X^j
t0 = time()
ci = [Qx([QQ(Cm[i+1, j+1]) for j in 0:324]) for i in 0:420]
# direct Horner: N = sum_i c_i psi^i phi^(420-i)
N = zero(Qx); ppow = [one(Qx)]
for e in 1:420
    push!(ppow, ppow[end] * phi)
end
spow = one(Qx)
for i in 0:420
    global N += ci[i+1] * spow * ppow[420-i+1]
    global spow *= psi
end
println("deg N = ", degree(N), "   (", round(time() - t0, digits = 1), " s)"); flush(stdout)
# squarefree decomposition (Yun)
function yun(f)
    out = []
    a0 = gcd(f, derivative(f)); b = divexact(f, a0); c = divexact(derivative(f), a0); d = c - derivative(b); i = 1
    while degree(b) > 0
        a = gcd(b, d); push!(out, (a, i))
        b = divexact(b, a); c = divexact(d, a); d = c - derivative(b); i += 1
    end
    out
end
for (a, i) in yun(N)
    degree(a) == 0 && continue
    println("multiplicity $i: degree $(degree(a))"); flush(stdout)
    if degree(a) <= 400
        fs = factor(a)
        println("   factor degrees: ", sort([degree(f) for (f, _) in fs]))
        for (f, _) in fs
            degree(f) <= 12 && println("     ", f)
        end
    end
end
