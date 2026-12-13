# H(k,X) = Res^D_{3,57}(E, Res^c_{6,7}(P,Q)) restricted to the line k = m X + b, at nodes X0 (fixed-degree Sylvester
# determinants, so specialization commutes with the resultants). Mode "exact": values over Q; mode "modp": over GF(p).
# usage: julia hline.jl exact|modp m b first last outfile [p]
include(joinpath(@__DIR__, "setup.jl"))
S = build_source()
mode = ARGS[1]
m = QQ(parse(BigInt, split(ARGS[2], "/")[1]), length(split(ARGS[2], "/")) > 1 ? parse(BigInt, split(ARGS[2], "/")[2]) : 1)
b = QQ(parse(BigInt, split(ARGS[3], "/")[1]), length(split(ARGS[3], "/")) > 1 ? parse(BigInt, split(ARGS[3], "/")[2]) : 1)
first_, last_ = parse(Int, ARGS[4]), parse(Int, ARGS[5])
outfile = ARGS[6]
F = mode == "exact" ? QQ : GF(parse(Int, ARGS[7]))
Fd, Dv = polynomial_ring(F, "D")
toF(x::QQFieldElem) = F == QQ ? x : F(numerator(x)) * inv(F(denominator(x)))
# coefficient table of a QR element in D (and c): returns Dict (dD, dc) => QQ
function dc_table(p)
    T = Dict{Tuple{Int,Int},QQFieldElem}()
    for (cf, ex) in zip(coefficients(p), exponent_vectors(p))
        key = (ex[3], ex[4]); T[key] = get(T, key, QQ(0)) + cf
    end
    T
end
# polynomials in c with coefficients in Fd, from a table, formal degree dcmax
function cpoly(T, dcmax)
    co = [zero(Fd) for _ in 0:dcmax]
    for ((dd, dc), v) in T
        co[dc+1] += toF(v) * Dv^dd
    end
    co
end
function sylvester(a::Vector, b::Vector, Rg)   # a, b ascending coefficient vectors with formal degrees length-1
    ma = length(a) - 1; nb = length(b) - 1; N = ma + nb
    Mt = zero_matrix(Rg, N, N)
    for i in 1:nb, j in 0:ma
        Mt[i, i+ma-j] = a[j+1]
    end
    for i in 1:ma, j in 0:nb
        Mt[nb+i, i+nb-j] = b[j+1]
    end
    Mt
end
res = Dict{Int,Any}()
t0 = time()
open(outfile, "w") do io
    for x0 in first_:last_
        X0 = QQ(x0); k0 = m * X0 + b
        Ek = evaluate(S.E, [1, 2], [QR(k0), QR(X0)])
        Pk = evaluate(S.P, [1, 2], [QR(k0), QR(X0)])
        Qk = evaluate(S.Q, [1, 2], [QR(k0), QR(X0)])
        Rm = det(sylvester(cpoly(dc_table(Pk), 6), cpoly(dc_table(Qk), 7), Fd))   # Res_c, formal (6,7)
        degree(Rm) <= 57 || error("R degree")
        Rv = [coeff(Rm, i) for i in 0:57]
        Ev = [toF(get(dc_table(Ek), (i, 0), QQ(0))) for i in 0:3]
        h = det(sylvester(Ev, Rv, F))                                               # Res_D, formal (3,57)
        println(io, x0, " ", h)
        flush(io)
    end
end
println("done ", first_, "..", last_, " in ", round(time() - t0, digits = 1), " s")
