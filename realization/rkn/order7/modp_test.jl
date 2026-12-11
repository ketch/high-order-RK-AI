# timing test: Groebner.jl over GF(p), with and without change matrix (no certificate; exploration only)
using Groebner, AbstractAlgebra
fn = ARGS[1]
p = parse(Int, ARGS[2])
lines = readlines(fn)
vars = String.(split(match(r"\((.*)\), dp", lines[2]).captures[1], ","))
ordkey = length(ARGS) >= 3 ? ARGS[3] : "dac"
blk(r) = filter(v -> occursin(r, v), vars)
v2 = vcat(blk(r"^d\d"), blk(r"^a\d"), blk(r"^c\d"))
ordkey == "dac" && (vars = vcat(v2, filter(v -> !(v in v2), vars)))
println("order: ", join(vars, ","))
R, X = polynomial_ring(GF(p), vars)
for (i, v) in enumerate(vars)
    @eval global $(Symbol(v)) = $(X[i])
end
body = rstrip(join(lines[4:end], "\n"), [';', '\n', ' '])
F = [eval(Meta.parse(e)) for e in split(body, ",\n")]
groebner(F[1:2]); groebner_with_change_matrix(F[1:2], ordering=DegRevLex())   # compile
t1 = @elapsed G = groebner(F, ordering=DegRevLex())
println("groebner mod $p: $(t1) s, length $(length(G))")
t2 = @elapsed (G2, M) = groebner_with_change_matrix(F, ordering=DegRevLex())
nt = sum(length(M[1, i]) for i in 1:length(F))
println("with change matrix mod $p: $(t2) s, length $(length(G2)), cofactor terms $(nt), max degree $(maximum(total_degree(M[1,i]) for i in 1:length(F) if !iszero(M[1,i])))")
