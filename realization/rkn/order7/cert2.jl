# Certificate of emptiness over Q, second route (for systems where cert.jl runs out of memory):
#  1. modulo a prime p, Groebner.jl's change matrix gives cofactors m_i with sum m_i f_i = 1 (mod p);
#  2. over Q, solve for cofactors with the same monomial supports: a linear system B x = e, solved exactly
#     (pivot rows and columns chosen modulo p, square subsystem solved over Q with FLINT through Nemo);
#  3. the cofactors are checked exactly (sum m_i f_i == 1 over QQ) and written for verify_cert.py.
# Only step 3 matters for correctness; steps 1-2 only find a candidate.
# usage: julia --project=jlenv cert2.jl sing/NAME.sing OUTPREFIX [maxcols]
using Groebner, AbstractAlgebra
import Nemo
fn, outp = ARGS[1], ARGS[2]
maxcols = length(ARGS) >= 3 ? parse(Int, ARGS[3]) : 12000
lines = readlines(fn)
vars = String.(split(match(r"\((.*)\), dp", lines[2]).captures[1], ","))
blk(r) = filter(v -> occursin(r, v), vars)
v2 = vcat(blk(r"^d\d"), blk(r"^a\d"), blk(r"^c\d"))
vars = vcat(v2, filter(v -> !(v in v2), vars))
@assert length(unique(vars)) == length(vars)
R, X = polynomial_ring(AbstractAlgebra.QQ, vars)
for (i, v) in enumerate(vars)
    @eval global $(Symbol(v)) = $(X[i])
end
body = rstrip(join(lines[4:end], "\n"), [';', '\n', ' '])
F = [eval(Meta.parse(e)) for e in split(body, ",\n")]
nv = length(vars)
println("$(fn): $(nv) variables, $(length(F)) polynomials")
# integer coefficients (the inputs have integer coefficients)
for f in F
    @assert all(isone(denominator(c)) for c in coefficients(f))
end
p = 2147483629
Fp_field = AbstractAlgebra.GF(p)
Rp, Xp = polynomial_ring(Fp_field, vars)
tomodp(f) = begin
    ctx = MPolyBuildCtx(Rp)
    for (c, e) in zip(coefficients(f), exponent_vectors(f))
        push_term!(ctx, Fp_field(BigInt(numerator(c))), e)
    end
    finish(ctx)
end
Fp = [tomodp(f) for f in F]
t1 = @elapsed (Gp, Mp) = groebner_with_change_matrix(Fp, ordering=DegRevLex())
println("mod p change matrix: $(t1) s, basis length $(length(Gp))")
@assert length(Gp) == 1 && isone(Gp[1])
supp = [collect(exponent_vectors(Mp[1, i])) for i in 1:length(F)]
cols = [(i, e) for i in 1:length(F) for e in supp[i]]
N = length(cols)
println("cofactor support: $(N) terms, max degree $(maximum(sum(e) for (i, e) in cols))")
N > maxcols && (println("RESULT support too large ($(N) > $(maxcols)); stopping"); exit(0))
# rows: monomials of the products x^e * f_i
rowidx = Dict{Vector{Int},Int}()
entries = Tuple{Int,Int,BigInt}[]
for (k, (i, e)) in enumerate(cols)
    for (c, ef) in zip(coefficients(F[i]), exponent_vectors(F[i]))
        m = e .+ ef
        r = get!(rowidx, m, length(rowidx) + 1)
        push!(entries, (r, k, BigInt(numerator(c))))
    end
end
nrows = length(rowidx)
onerow = get!(rowidx, zeros(Int, nv), length(rowidx) + 1)
nrows = length(rowidx)
println("linear system: $(nrows) x $(N), $(length(entries)) nonzeros")
# modulo p: dense rref of [B | e] to find pivot columns; then pivot rows from B[:, pivcols]^T
Bp = Nemo.zero_matrix(Nemo.Native.GF(p), nrows, N)
for (r, k, c) in entries
    Bp[r, k] += c
end
rk, Brref = Nemo.rref(Bp)
pivcols = Int[]
let j = 1
    for i in 1:rk
        while iszero(Brref[i, j]); j += 1; end
        push!(pivcols, j); j += 1
    end
end
println("rank mod p: $(rk)")
Bt = Nemo.transpose(Bp[:, pivcols])
rk2, Btrref = Nemo.rref(Bt)
@assert rk2 == rk
pivrows = Int[]
let j = 1
    for i in 1:rk2
        while iszero(Btrref[i, j]); j += 1; end
        push!(pivrows, j); j += 1
    end
end
# exact square solve over Q
S = Nemo.zero_matrix(Nemo.QQ, rk, rk)
pr = Dict(r => a for (a, r) in enumerate(pivrows))
pc = Dict(k => a for (a, k) in enumerate(pivcols))
for (r, k, c) in entries
    if haskey(pr, r) && haskey(pc, k)
        S[pr[r], pc[k]] += c
    end
end
rhs = Nemo.zero_matrix(Nemo.QQ, rk, 1)
haskey(pr, onerow) && (rhs[pr[onerow], 1] = 1)
t2 = @elapsed sol = Nemo.solve(S, rhs; side=:right)
println("exact solve over Q: $(t2) s")
# assemble cofactors over QQ
M = [zero(R) for _ in 1:length(F)]
for (a, k) in enumerate(pivcols)
    (i, e) = cols[k]
    c = sol[a, 1]
    iszero(c) && continue
    ctx = MPolyBuildCtx(R)
    push_term!(ctx, AbstractAlgebra.QQ(BigInt(numerator(c)), BigInt(denominator(c))), e)
    M[i] += finish(ctx)
end
Ssum = sum(M[i] * F[i] for i in 1:length(F))
ok = Ssum == one(R)
nterms = sum(length(m) for m in M)
println("CERT $(basename(fn)): 1 = sum m_i f_i over QQ checked exactly: $(ok); cofactor terms $(nterms), max cofactor degree $(maximum(total_degree(m) for m in M if !iszero(m)))")
if ok
    open(outp * ".cert", "w") do io
        println(io, join(vars, ","))
        for m in M
            println(io, string(m))
        end
    end
else
    println("RESULT $(basename(fn)): exact check failed (support or pivots not valid over Q)")
end
