# High-precision refinement of numerical RKN solutions (BigFloat, exact right-hand sides).
# Levenberg-Marquardt with damping mu = ||r||^2 (Yamashita-Fukushima; quadratic convergence to a solution set that
# satisfies a local error bound, also when the set is positive-dimensional), mu raised by 100x until the residual decreases, Jacobian by ForwardDiff over BigFloat.
# Usage: julia refine_bf.jl progexact p s infile outfile [bits=512] [maxit=60] [extra]
#   progexact from rkn_prog_exact.py (all SN-trees of order <= p, exact rhs);
#   infile: raw file (2nd line = A strictly lower row by row, c, d, b) or a method file ("a i j v", "c i v", "d i v", "b i v").
#   extra (optional): structure equations kept during refinement, same syntax as the search driver (e.g. "R26" c_2 = c_6).
# Prints the residual history, max|x|, and the singular values of J at the end (Float64), from which the local dimension
# of the solution set (number of unknowns minus numerical rank) is read.
using LinearAlgebra, ForwardDiff, Printf

const progfile = ARGS[1]; const p = parse(Int, ARGS[2]); const s = parse(Int, ARGS[3])
const infile = ARGS[4]; const outfile = ARGS[5]
const bits = length(ARGS) >= 6 ? parse(Int, ARGS[6]) : 512
const maxit = length(ARGS) >= 7 ? parse(Int, ARGS[7]) : 60
const extra = length(ARGS) >= 8 ? ARGS[8] : ""
setprecision(BigFloat, bits)

function parse_rat(str)
    if occursin('/', str)
        a, b = split(str, '/'); return parse(BigInt, a) // parse(BigInt, b)
    end
    error("expected a fraction, got $str")
end
const lines = readlines(progfile)
const nt = parse(Int, split(lines[1])[1]); const nc = parse(Int, split(lines[1])[2])
const K = Int[]; const KIDS = Vector{Vector{Int}}(); const DR = Rational{BigInt}[]; const BF = Bool[]; const BR = Rational{BigInt}[]
for l in lines[2:end]
    f = split(l); k = parse(Int, f[1]); m = parse(Int, f[2])
    push!(K, k); push!(KIDS, parse.(Int, f[3:2+m])); push!(DR, parse_rat(f[4+m])); push!(BF, f[5+m] == "1"); push!(BR, parse_rat(f[6+m]))
end
const NA = s * (s - 1) ÷ 2; const P = NA + 3s
const Aidx = zeros(Int, s, s); let q = 0; for i in 1:s, j in 1:i-1; q += 1; Aidx[i, j] = q; end; end

function residual(x::AbstractVector{T}) where T
    A = zeros(T, s, s); for i in 1:s, j in 1:i-1; A[i, j] = x[Aidx[i, j]]; end
    c = x[NA+1:NA+s]; d = x[NA+s+1:NA+2s]; b = x[NA+2s+1:NA+3s]
    V = Vector{Vector{T}}(undef, nt)
    r = T[]
    for t in 1:nt
        v = K[t] == 0 ? ones(T, s) : c .^ K[t]
        for u in KIDS[t]; v = v .* (A * V[u]); end
        V[t] = v
        push!(r, (dot(d, v) - T(DR[t])) / T(DR[t]))
        BF[t] && push!(r, (dot(b, v) - T(BR[t])) / T(BR[t]))
    end
    for m in eachmatch(r"R(\d+)_(\d+)", extra)
        i, j = parse(Int, m.captures[1]), parse(Int, m.captures[2]); push!(r, c[i] - c[j])
    end
    r
end

function readx(fn)
    L = filter(l -> !startswith(l, "#") && !isempty(strip(l)), readlines(fn))
    x = zeros(BigFloat, P)
    if length(split(L[1])) == P
        x .= parse.(BigFloat, split(L[1]))
    else
        for l in L
            f = split(l)
            if f[1] == "a"; x[Aidx[parse(Int, f[2]), parse(Int, f[3])]] = parse(BigFloat, f[4])
            elseif f[1] == "c"; x[NA+parse(Int, f[2])] = parse(BigFloat, f[3])
            elseif f[1] == "d"; x[NA+s+parse(Int, f[2])] = parse(BigFloat, f[3])
            elseif f[1] == "b"; x[NA+2s+parse(Int, f[2])] = parse(BigFloat, f[3])
            end
        end
    end
    x
end

x = readx(infile)
hist = Float64[]
r = residual(x); nr = norm(r); push!(hist, Float64(nr))
tol = BigFloat(10)^(-(round(Int, bits * log10(2)) - 25))
for it in 1:maxit
    global x, r, nr
    nr < tol && break
    J = ForwardDiff.jacobian(residual, x)
    JtJ = J' * J; g = J' * r
    mu = nr^2      # Yamashita-Fukushima damping; increased until the residual decreases
    ok = false
    for tries in 1:40
        xn = x - (JtJ + mu * I) \ g; rn = residual(xn); nrn = norm(rn)
        if nrn < nr
            x, r, nr = xn, rn, nrn; ok = true; break
        end
        mu *= 100
    end
    ok || (println("no decrease at iteration $it"); break)
    push!(hist, Float64(nr))
end
println("history: ", join([@sprintf("%.1e", h) for h in hist], " "))
println(@sprintf("final residual 2-norm %.3e  max|x| %.4g", Float64(nr), Float64(maximum(abs, x))))
J = Float64.(ForwardDiff.jacobian(residual, x))
sv = svdvals(J)
rk = count(>(1e-10 * sv[1]), sv)
println(@sprintf("singular values of J: largest %.3e; rank (rel. tol 1e-10) %d of %d unknowns -> local dimension %d", sv[1], rk, P, P - rk))
println("smallest 12 singular values: ", join([@sprintf("%.2e", v) for v in sv[max(1, end-11):end]], " "))
c = x[NA+1:NA+s]
println("c = ", join([@sprintf("%.15f", Float64(v)) for v in c], " "))
open(outfile, "w") do f
    println(f, "# explicit RKN method for y'' = f(t, y), order $p (all SN-tree conditions), $s stages")
    println(f, "# source: $(basename(infile)); refined by refine_bf.jl ($bits bits): residual 2-norm (gamma-scaled) ", @sprintf("%.3e", Float64(nr)), "; extra: '$(extra)'")
    println(f, "# lines: \"a i j value\" (abar, strictly lower), \"c i value\", \"d i value\" (weights of y'), \"b i value\" (weights of y = bbar)")
    for i in 1:s, j in 1:i-1; println(f, "a $i $j ", string(round(x[Aidx[i, j]], sigdigits = 80))); end
    for i in 1:s; println(f, "c $i ", string(round(x[NA+i], sigdigits = 80))); end
    for i in 1:s; println(f, "d $i ", string(round(x[NA+s+i], sigdigits = 80))); end
    for i in 1:s; println(f, "b $i ", string(round(x[NA+2s+i], sigdigits = 80))); end
end
println("wrote $outfile")
