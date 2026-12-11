# Groebner basis (Groebner.jl, F4) of an msolve input file over GF(P), as an alternative to msolve.
# Usage: julia --project=<env with Groebner, AbstractAlgebra> gb.jl file.ms
# Prints: whether the basis is [1], the number of basis elements, and the leading monomials (degrevlex).
using Groebner, AbstractAlgebra
fn = ARGS[1]
lines = readlines(fn)
vars = split(strip(lines[1]), ",")
P = parse(Int, strip(lines[2]))
@assert P > 0 "characteristic 0 not supported here"
body = join(lines[3:end], "\n")
polys_s = split(body, ",\n")
F = GF(P)
R, xs = polynomial_ring(F, String.(vars); internal_ordering = :degrevlex)
env = Dict(Symbol(v) => x for (v, x) in zip(vars, xs))
function ev(ex)
    if ex isa Symbol
        return env[ex]
    elseif ex isa Integer
        return R(F(ex))
    elseif ex isa Expr && ex.head == :call
        args = map(ev, ex.args[2:end])
        op = ex.args[1]
        if op == :+; return sum(args)
        elseif op == :-; return length(args) == 1 ? -args[1] : args[1] - sum(args[2:end])
        elseif op == :*; return prod(args)
        elseif op == :^; return args[1]^Int(ex.args[3])
        end
    end
    error("cannot parse $ex")
end
polys = [ev(Meta.parse(strip(s))) for s in polys_s if !isempty(strip(s))]
println("$(length(vars)) variables, $(length(polys)) polynomials, P = $P"); flush(stdout)
t0 = time()
G = groebner(polys; ordering = DegRevLex())
println("time $(round(time() - t0, digits = 1)) s, basis size $(length(G))")
if length(G) == 1 && is_constant(G[1])
    println("RESULT [1]")
else
    println("RESULT not [1]; leading monomials:")
    println(join(string.(leading_monomial.(G)), ", "))
end
