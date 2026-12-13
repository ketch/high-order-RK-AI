# exploration: identify the factors of H'(k0, X) by guard resultants at one k0 modulo p
include(joinpath(@__DIR__, "modeval.jl"))
cv, S, E, P, Q = make_curve()
p = 2147483587
k0 = parse(Int, get(ARGS, 1, "12345"))
F = GF(p); Fx, z = polynomial_ring(F, "X"); FxD, w = polynomial_ring(Fx, "D")
# mpoly in (k,X,D,c) -> element of FxD at k=k0, c=c0
function spec(pp; c0 = 0)
    r = zero(FxD)
    for (cf, ex) in zip(coefficients(pp), exponent_vectors(pp))
        r += F(numerator(cf)) * inv(F(denominator(cf))) * F(k0)^ex[1] * F(c0)^ex[4] * z^ex[2] * w^ex[3]
    end
    r
end
function cpart(pp, j)   # coefficient of c^j
    r = zero(FxD)
    for (cf, ex) in zip(coefficients(pp), exponent_vectors(pp))
        ex[4] == j || continue
        r += F(numerator(cf)) * inv(F(denominator(cf))) * F(k0)^ex[1] * z^ex[2] * w^ex[3]
    end
    r
end
xs = Int[]; ys = Int[]; x = 1000
Ek = at_k(cv.E, k0, p); Pk = at_k(cv.P, k0, p); Qk = at_k(cv.Q, k0, p)
while length(xs) < 710
    global x += 7
    h = Hval(Ek, Pk, Qk, x, p); h === nothing && continue
    push!(xs, x); push!(ys, h)
end
Hx = Fx([F(c) for c in interp(xs[1:703], ys[1:703], p)])
Es = spec(E)
guards = Dict{String,Any}()
guards["X"] = z
guards["delta"] = 6 * k0 * z^2 - 15 * k0 * z + 10 * k0 - 4 * z^3 + 9 * z^2 - 5 * z
for j in 1:6
    guards["n$j"] = coeff(spec(S.n[j]), 0)
end
guards["La"] = coeff(spec(S.La), 0); guards["Lb"] = coeff(spec(S.Lb), 0)
guards["E0"] = coeff(Es, 0); guards["E3"] = coeff(Es, 3)
guards["discE"] = discriminant(Es)
for (nm, q) in [("u", S.u), ("t", S.t), ("sg", S.sg), ("bb", S.bb)]
    guards["Res(E,$nm)"] = resultant(Es, spec(q))
end
guards["Res(E,P0)"] = resultant(Es, cpart(P, 0)); guards["Res(E,Q0)"] = resultant(Es, cpart(Q, 0))
guards["Res(E,P6)"] = resultant(Es, cpart(P, 6)); guards["Res(E,Q7)"] = resultant(Es, cpart(Q, 7))
guards["Res(E,u-t)"] = resultant(Es, spec(S.u) * w - spec(S.t))       # D = T
guards["Res(E,D-X)"] = resultant(Es, w - z)
guards["Res(E,t-Xu)"] = resultant(Es, spec(S.t) - z * spec(S.u))        # T = X
fa = factor(Hx)
println("H' degree ", degree(Hx))
for (f, m) in sort(collect(fa), by = x -> (x[2], degree(x[1])))
    hits = String[]
    for (nm, g) in guards
        iszero(g) && continue
        if iszero(rem(g, f))
            push!(hits, nm)
        end
    end
    println("deg ", degree(f), " mult ", m, " divides: ", join(sort(hits), ", "))
end
for (nm, g) in sort(collect(guards), by = first)
    println(nm, " degree ", iszero(g) ? -1 : degree(g))
end
