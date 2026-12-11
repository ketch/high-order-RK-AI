# Emptiness over Q through a homogeneous Groebner basis (third route).
# The generators f_i are homogenized with a new variable h (smallest in DegRevLex). For the homogeneous ideal
# J = <f_i^h>, Groebner.jl with certify=true returns a basis that is guaranteed correct (its documentation: "the result
# is guaranteed to be correct in case the ideal is homogeneous"; Arnold's Hilbert-function argument). If the basis
# contains a pure power h^k, then setting h = 1 gives 1 in <f_i>, i.e. the system has no solution over C.
# The basis is written to OUTPREFIX.hgb for independent checks.
# usage: julia --project=jlenv cert_h.jl sing/NAME.sing OUTPREFIX [file|dac]  (variable order; default: as in the file)
using Groebner, AbstractAlgebra
fn, outp = ARGS[1], ARGS[2]
lines = readlines(fn)
vars = String.(split(match(r"\((.*)\), dp", lines[2]).captures[1], ","))
ordkey = length(ARGS) >= 3 ? ARGS[3] : "file"
blk(r) = filter(v -> occursin(r, v), vars)
v2 = vcat(blk(r"^d\d"), blk(r"^a\d"), blk(r"^c\d"))
ordkey == "dac" && (vars = vcat(v2, filter(v -> !(v in v2), vars)))
@assert length(unique(vars)) == length(vars) && !("h" in vars)
R, X = polynomial_ring(QQ, vars)
for (i, v) in enumerate(vars)
    @eval global $(Symbol(v)) = $(X[i])
end
body = rstrip(join(lines[4:end], "\n"), [';', '\n', ' '])
F = [eval(Meta.parse(e)) for e in split(body, ",\n")]
Rh, Xh = polynomial_ring(QQ, vcat(vars, ["h"]))
nv = length(vars)
homog(f) = begin
    D = total_degree(f)
    ctx = MPolyBuildCtx(Rh)
    for (c, e) in zip(coefficients(f), exponent_vectors(f))
        push_term!(ctx, c, vcat(e, [D - sum(e)]))
    end
    finish(ctx)
end
Fh = [homog(f) for f in F]
println("$(fn): $(nv) variables + h, $(length(Fh)) homogeneous generators")
t = @elapsed G = groebner(Fh, ordering=DegRevLex(), certify=true)
ispureh(g) = length(g) == 1 && all(e -> all(iszero, e[1:nv]), collect(exponent_vectors(g)))
hp = filter(ispureh, G)
println("certified homogeneous basis: $(t) s, $(length(G)) elements; pure powers of h: ",
        isempty(hp) ? "none" : string(hp))
if !isempty(hp)
    println("HCERT $(basename(fn)): h^$(total_degree(hp[1])) in <f_i^h> (certified homogeneous basis) => 1 in <f_i>: EMPTY")
else
    println("RESULT $(basename(fn)): no pure power of h in the basis")
end
open(outp * ".hgb", "w") do io
    println(io, join(vcat(vars, ["h"]), ","))
    for g in G
        println(io, string(g))
    end
end
