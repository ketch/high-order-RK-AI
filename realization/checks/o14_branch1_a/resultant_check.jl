# resultant_check.jl: independent exact recomputation of R1 = Res_X(D_Y(X), Delta) (AbstractAlgebra,
# pure Julia, generic subresultant code; not Singular, not FLINT) and comparison with R1_Q.txt.
using AbstractAlgebra
include(joinpath(@__DIR__, "bbcert.jl"))
const T0 = time()
logm(a...) = (println(round(time() - T0, digits = 1), " ", a...); flush(stdout))
R, (Y, c, b) = polynomial_ring(ZZ, ["Y", "c", "b"])
S, X = polynomial_ring(R, "X")
P = Dict(split(l)[1] => join(split(l)[2:end], "") for l in eachline("b1_polys.txt") if !isempty(strip(l)))
function ev(s, env)
    ex = Meta.parse(s)
    f = eval(Expr(:->, Expr(:tuple, :X, :Y, :c, :b), ex))
    Base.invokelatest(f, env...)
end
Xr = ev(P["Xr"], (X, S(Y), S(c), S(b)))
V = ev(P["V"], (X, S(Y), S(c), S(b)))
logm("deg_X Xr = ", degree(Xr), ", deg_X V = ", degree(V))
r = resultant(Xr, V)
logm("resultant computed: ", length(r), " terms")
d1 = BB.parse_poly(read("R1_Q.txt", String))
all(isone(denominator(v)) for v in values(d1)) || error("R1 not integral")
C = MPolyBuildCtx(R)
for (k, v) in d1; push_term!(C, ZZ(numerator(v)), [k[1], k[2], k[3]]); end
R1 = finish(C)
logm("R1_Q.txt: ", length(R1), " terms")
lr = leading_coefficient(r); l1 = leading_coefficient(R1)
ok = l1 * r == lr * R1
logm("Res_X(Xr, V) = (", lr, "/", l1, ") * R1: ", ok)
g = content(r)
logm("content of the resultant: ", g)
