# Independent Gauss-Newton test (BigFloat) of the 28-stage linear-order-10 method:
# does Newton converge quadratically from the stored point and from small perturbations of it?
# Own code: caterpillar conditions gamma_w * b w 1 - 1 (words w in A, C of length <= 9, not ending in C),
# Jacobian by prefix rows and suffix columns, pivoted QR truncated at the largest gap of |R_kk|.
# Usage: [MINR=1e-30] julia gn_lin.jl METHODFILE PREC_BITS SEED PERT ITERS
using LinearAlgebra, Random, Printf

const file = ARGS[1]
setprecision(BigFloat, parse(Int, ARGS[2]))
const seed = parse(Int, ARGS[3])
const pert = parse(BigFloat, ARGS[4])
const iters = parse(Int, ARGS[5])
const P = 10

function readtab(f)
    A = Dict{Tuple{Int,Int},BigFloat}(); b = Dict{Int,BigFloat}()
    for l in eachline(f)
        l = strip(l); (isempty(l) || startswith(l, "#")) && continue
        t = split(l)
        if t[1] == "a"; A[(parse(Int, t[2]), parse(Int, t[3]))] = parse(BigFloat, t[4])
        elseif t[1] == "b"; b[parse(Int, t[2])] = parse(BigFloat, t[3])
        else error("bad line $l") end
    end
    s = maximum(keys(b))
    return s, A, b
end

s, Ad, bd = readtab(file)
lev = zeros(Int, s)
for i in 2:s
    deps = [j for (ii, j) in keys(Ad) if ii == i]
    lev[i] = isempty(deps) ? 0 : 1 + maximum(lev[deps])
end
mask = [(i, j) for i in 1:s for j in 1:i-1 if lev[j] < lev[i]]
@assert all(k -> k in mask, keys(Ad))
na = length(mask); nx = na + s
println("stages $s, levels ", [count(==(k), lev) for k in 0:maximum(lev)], ", unknowns $nx (a: $na, b: $s)")

# words as vectors of Bool (true = A), applied right to left; exclude words ending in C (redundant since c = A1)
words = Vector{Vector{Bool}}([Bool[]])
for L in 1:P-1, bits in 0:(2^L-1)
    w = [((bits >> k) & 1) == 1 for k in 0:L-1]
    w[end] || continue
    push!(words, w)
end
@assert length(words) == 2^(P-1)
function qint(w)  # <Q_w> exactly as a Rational
    coef = 1 // 1; k = 0
    for X in reverse(w)
        if X; coef //= (k + 1) end
        k += 1
    end
    return coef // (k + 1)
end
gam = [BigFloat(1 // qint(w)) for w in words]

function unpack(x)
    A = zeros(BigFloat, s, s)
    for (k, (i, j)) in enumerate(mask); A[i, j] = x[k] end
    return A, x[na+1:end]
end
function resjac(x)
    A, b = unpack(x)
    c = A * ones(BigFloat, s)
    m = length(words)
    r = zeros(BigFloat, m); J = zeros(BigFloat, m, nx)
    for (q, w) in enumerate(words)
        L = length(w)
        # suffix columns v[k] = (X_k ... X_L) 1, k = L+1 .. 1 ; prefix rows u[k] = b X_1 ... X_{k-1}
        v = Vector{Vector{BigFloat}}(undef, L + 1)
        v[L+1] = ones(BigFloat, s)
        for k in L:-1:1
            v[k] = w[k] ? A * v[k+1] : c .* v[k+1]
        end
        u = Vector{Vector{BigFloat}}(undef, L + 1)
        u[1] = copy(b)
        for k in 1:L
            u[k+1] = w[k] ? (transpose(A) * u[k]) : (c .* u[k])
        end
        r[q] = gam[q] * dot(b, v[1]) - 1
        for (kk, (i, j)) in enumerate(mask)
            acc = zero(BigFloat)
            for k in 1:L
                # position k: letter X_k between prefix u[k] and suffix v[k+1]
                acc += w[k] ? u[k][i] * v[k+1][j] : u[k][i] * v[k+1][i]
            end
            J[q, kk] = gam[q] * acc
        end
        for i in 1:s; J[q, na+i] = gam[q] * v[1][i] end
    end
    return r, J
end

x0 = zeros(BigFloat, nx)
for (k, ij) in enumerate(mask); x0[k] = Ad[ij] end
for i in 1:s; x0[na+i] = bd[i] end

# Jacobian check against central differences at the stored point (a few columns)
r0, J0 = resjac(x0)
let h = BigFloat(10)^(-30), errmax = zero(BigFloat)
    for col in [1, 7, na ÷ 2, na, na + 3, nx]
        e = zeros(BigFloat, nx); e[col] = h
        rp, _ = resjac(x0 + e); rm, _ = resjac(x0 - e)
        errmax = max(errmax, maximum(abs.((rp - rm) / (2h) - J0[:, col])) / max(1, maximum(abs.(J0[:, col]))))
    end
    @printf("Jacobian vs central differences (6 columns): max relative error %.2e\n", Float64(errmax))
end

rng = MersenneTwister(seed)
x = x0 + pert * randn(rng, nx) .* max.(abs.(x0), 1e-3)
@printf("seed %d, relative perturbation %.1e\n", seed, Float64(pert))
for it in 0:iters
    r, J = resjac(x)
    @printf("iter %d: max |gamma b w 1 - 1| = %.3e\n", it, Float64(maximum(abs.(r))))
    it == iters && break
    F = qr(J, ColumnNorm())
    d = abs.(diag(F.R))
    lg = log10.(d ./ d[1] .+ BigFloat(10)^(-precision(BigFloat) ÷ 3))
    gaps = [lg[k] - lg[k+1] for k in 1:length(d)-1]
    # only gaps whose upper value is above MINR * |R_11| count (MINR from the environment, default 0 = all)
    minr = parse(BigFloat, get(ENV, "MINR", "0"))
    for kk in 1:length(gaps); d[kk] / d[1] > minr || (gaps[kk] = -Inf) end
    k = argmax(gaps)
    @printf("   pivoted QR: rank chosen %d (gap %.1f decades, |R_kk|/|R_11| = %.2e then %.2e)\n",
            k, Float64(gaps[k]), Float64(d[k] / d[1]), Float64(d[k+1] / d[1]))
    Qtr = (F.Q' * r)[1:k]
    y = UpperTriangular(F.R[1:k, 1:k]) \ Qtr
    dx = zeros(BigFloat, nx); dx[F.p[1:k]] = y
    global x = x - dx
    @printf("   step norm %.3e\n", Float64(norm(dx)))
end
@printf("distance from the stored point: %.3e\n", Float64(maximum(abs.(x - x0))))
