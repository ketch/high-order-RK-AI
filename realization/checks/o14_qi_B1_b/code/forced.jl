# The seven candidate forced divisors of H(k,X) (bb/first-pivot-proof.md table), computed from the own polynomials.
# Writes work/forced.txt (one polynomial per line: name total_degree poly) and prints factorizations.
include(joinpath(@__DIR__, "setup.jl"))
S = build_source()
k, X, D, c = kk, XX, DD, cc
sylv_res(a, b, v) = resultant(a, b, v)
fac(p) = factor(p)
out = Dict{String,typeof(k)}()
out["k"] = k; out["X"] = X; out["delta"] = S.delta
E0 = evaluate(S.E, [3], [zero(QR)])
for (f, e) in fac(E0)
    println("E(0) factor: total degree ", totdeg_kX(f), " multiplicity ", e)
    totdeg_kX(f) == 11 && (out["L11"] = f)
end
println("deg_D E = ", degree(S.E, 3), ", deg_D t = ", degree(S.t, 3))
rEt = sylv_res(S.E, S.t, 3)
for (f, e) in fac(rEt)
    d = totdeg_kX(f)
    println("Res_D(E,t) factor: total degree ", d, " multiplicity ", e, "  degrees (k,X) ", degree(f, 1), " ", degree(f, 2))
    if d == 22 || d == 25
        out[d == 22 ? "L22" : "L25"] = f
    end
end
for (f, e) in fac(S.n[6])
    totdeg_kX(f) == 3 && (out["L3"] = f)
end
mkpath("work")
open("work/forced.txt", "w") do io
    for nm in ["k", "X", "delta", "L11", "L22", "L25", "L3"]
        println(io, nm, " ", totdeg_kX(out[nm]), " ", out[nm])
    end
end
println("written work/forced.txt with ", length(out), " divisors")
