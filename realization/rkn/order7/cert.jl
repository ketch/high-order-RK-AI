# Certificate of emptiness over Q: Groebner.jl (groebner_with_change_matrix, DegRevLex) on a system written by gen7.py in
# Singular format; if the basis is [1], the change matrix row gives 1 = sum_i m_i f_i over Q, which is checked here in exact
# arithmetic (AbstractAlgebra over QQ) and written to a file for an independent check (verify_cert.py).
# usage: julia --project=jlenv cert.jl sing/NAME.sing OUTPREFIX [order: dac|acd]
using Groebner, AbstractAlgebra
fn, outp = ARGS[1], ARGS[2]
ordkey = length(ARGS) >= 3 ? ARGS[3] : "dac"
lines = readlines(fn)
vars = String.(split(match(r"\((.*)\), dp", lines[2]).captures[1], ","))
if ordkey == "dac"
    blk(r) = filter(v -> occursin(r, v), vars)
    v2 = vcat(blk(r"^d\d"), blk(r"^a\d"), blk(r"^c\d"))
    vars = vcat(v2, filter(v -> !(v in v2), vars))   # auxiliary unknowns (al*, be*, ga*) last
end
@assert length(unique(vars)) == length(vars)
R, X = polynomial_ring(QQ, vars)
for (i, v) in enumerate(vars)
    @eval global $(Symbol(v)) = $(X[i])
end
body = rstrip(join(lines[4:end], "\n"), [';', '\n', ' '])
exprs = split(body, ",\n")
F = [eval(Meta.parse(e)) for e in exprs]
println("$(fn): $(length(vars)) variables, $(length(F)) polynomials, order $(ordkey)")
t = @elapsed (G, M) = groebner_with_change_matrix(F, ordering=DegRevLex())
println("groebner_with_change_matrix: $(t) s, basis length $(length(G))")
if length(G) == 1 && G[1] == one(R)
    t2 = @elapsed S = sum(M[1, i] * F[i] for i in 1:length(F))
    ok = S == one(R)
    nterms = sum(length(M[1, i]) for i in 1:length(F))
    maxdeg = maximum(total_degree(M[1, i]) for i in 1:length(F) if !iszero(M[1, i]); init=0)
    println("CERT $(basename(fn)): 1 = sum m_i f_i over QQ checked exactly: $(ok) ($(t2) s); cofactor terms $(nterms), max cofactor degree $(maxdeg)")
    open(outp * ".cert", "w") do io
        println(io, join(vars, ","))
        for i in 1:length(F)
            println(io, string(M[1, i]))
        end
    end
else
    println("RESULT $(basename(fn)): basis is not [1]: ", length(G) <= 20 ? string(G) : "$(length(G)) elements")
end
