# Unit tests of effb.jl, and the order check of stored / control methods.
# usage: julia test_effb.jl [method files ...]
include(joinpath(@__DIR__, "effb.jl"))
using .EffB, LinearAlgebra, Random, Printf
setprecision(BigFloat, 512)

tb = EffB.build_tables(7)
cnt = [count(==(n), tb.ord) for n in 1:7]
@printf("tree counts by order: %s (expected 1 1 2 4 9 20 48)\n", string(cnt))
@assert cnt == [1, 1, 2, 4, 9, 20, 48]
tallstr = "()"
for k in 2:7
    global tallstr = "(" * tallstr * ")"
end
tall = tb.idx[tallstr]
@assert tb.gamI[tall] == 5040
bush = tb.idx["(" * "()"^6 * ")"]
@assert tb.gamI[bush] == 7
println("gamma(tall_7) = 5040, gamma(bush_7) = 7: ok")

# 1. composition against concatenated RK tableaux ("method 1 first, then method 2")
rng = MersenneTwister(1)
for trial in 1:3
    s1, s2 = 3 + trial, 4
    A1 = tril(randn(rng, s1, s1), -1); b1 = randn(rng, s1)
    A2 = tril(randn(rng, s2, s2), -1); b2 = randn(rng, s2)
    A = zeros(s1 + s2, s1 + s2); A[1:s1, 1:s1] = A1
    A[s1+1:end, 1:s1] .= b1'; A[s1+1:end, s1+1:end] = A2
    b = vcat(b1, b2)
    a1 = EffB.alpha_rk_bil(A1, b1, tb); a2 = EffB.alpha_rk_bil(A2, b2, tb)
    ac = EffB.alpha_rk_bil(A, b, tb)
    err = maximum(abs, EffB.compose(a1, a2, tb) - ac)
    errswap = maximum(abs, EffB.compose(a2, a1, tb) - ac)
    @printf("concatenation test %d: |a1.a2 - alpha(concat)| = %.2e (other order: %.2e)\n", trial, err, errswap)
    @assert err < 1e-10 * max(1, maximum(abs, ac))
end
# 2. exact flow: e.e = 2^|t| e
e = EffB.exact_char(tb, BigFloat)
ee = EffB.compose(e, e, tb)
@assert maximum(abs, ee .- [BigFloat(2)^tb.ord[k] * e[k] for k in eachindex(e)]) < big"1e-100"
println("e.e = 2^|t| e: ok")
# 3. classical RK4: alpha = e through order 4, not at order 5
A = [0 0 0 0; 0.5 0 0 0; 0 0.5 0 0; 0 0 1 0.0]; b = [1, 2, 2, 1] / 6
al = EffB.alpha_rk_bil(A, b, tb)
ee = EffB.exact_char(tb, Float64)
m4 = maximum(abs(al[k] - ee[k]) for k in eachindex(al) if tb.ord[k] <= 4)
m5 = maximum(abs(al[k] - ee[k]) for k in eachindex(al) if tb.ord[k] == 5)
@printf("RK4: max |alpha - e| order <= 4: %.1e, order 5: %.1e\n", m4, m5)
@assert m4 < 1e-15 && m5 > 1e-3

# ---------------- reading stored methods ----------------
function parse_bracket(str)
    par = Int[]; stack = Int[]
    for ch in str
        if ch == '['
            push!(par, isempty(stack) ? 0 : stack[end]); push!(stack, length(par))
        elseif ch == ']'
            pop!(stack)
        end
    end
    return EffB.canon(par, 1)
end

function read_method(fn)
    A = Dict{Tuple{Int,Int},BigFloat}(); b = Dict{Int,BigFloat}(); beta = Dict{String,BigFloat}()
    for ln in eachline(fn)
        startswith(ln, "#") && continue
        w = split(ln)
        isempty(w) && continue
        if w[1] == "a"
            A[(parse(Int, w[2]), parse(Int, w[3]))] = parse(BigFloat, w[4])
        elseif w[1] == "b"
            b[parse(Int, w[2])] = parse(BigFloat, w[3])
        elseif w[1] == "beta"
            beta[parse_bracket(w[2])] = parse(BigFloat, w[3])
        end
    end
    s = maximum(keys(b))
    Am = zeros(BigFloat, s, s)
    for ((i, j), v) in A
        Am[i, j] = v
    end
    return Am, [b[i] for i in 1:s], beta
end

# own beta solve with A, b fixed: damped Gauss-Newton in BigFloat from beta = 0
function solve_beta(A, b, tb; iters=40)
    e = EffB.exact_char(tb, BigFloat)
    al = EffB.alpha_rk_bil(A, b, tb)
    nb = length(tb.betaidx)
    function f(y::AbstractVector{T}) where {T}
        beta = zeros(T, length(tb.names)); beta[tb.betaidx] = y
        return EffB.Eres(T.(al), beta, tb, T.(e)) .* tb.gam
    end
    y = zeros(BigFloat, nb)
    hist = BigFloat[]
    for it in 1:iters
        r = f(y); push!(hist, maximum(abs, r))
        hist[end] < big"1e-150" && break
        J = EffB.ForwardDiff.jacobian(f, y)
        y = y - ((J' * J + dot(r, r) * I) \ (J' * r))
    end
    return y, hist
end

function check_file(fn)
    A, b, betad = read_method(fn)
    s = length(b)
    al = EffB.alpha_rk_bil(A, b, tb)
    beta = zeros(BigFloat, length(tb.names))
    for (k, v) in betad
        beta[tb.idx[k]] = v
    end
    E = EffB.Eres(al, beta, tb, e) .* tb.gam
    r_stored = maximum(abs, E)
    y, hist = solve_beta(A, b, tb)
    # classical order
    co = 0
    for q in 1:7
        if maximum(abs(al[k] - e[k]) for k in eachindex(al) if tb.ord[k] == q) < big"1e-40"
            co = q
        else
            break
        end
    end
    c = vec(sum(A, dims=2))
    gap = minimum(abs(c[i] - c[j]) for i in 1:s-1 for j in i+1:s)
    d1 = maximum(abs, A' * b .- b .* (1 .- c))
    @printf("%s\n  s=%d  res with stored beta %.2e | own beta solve (from 0) %.2e after %d GN steps | classical order %d | gap %.3e | D(1) defect %.1e | max|A,b| %.2f\n",
        basename(fn), s, Float64(r_stored), Float64(hist[end]), length(hist) - 1, co, Float64(gap), Float64(d1), Float64(max(maximum(abs, A), maximum(abs, b))))
end

for fn in ARGS
    check_file(fn)
end
