# Check B, round 8: C'(k, X) = H'(k, X) / (X^58 delta^38 L25^13 L3^3 L11 L22 k^58) modulo primes p < 2^31.
# Bidegree bound (324 in X, 420 in k): deg_X H' <= 702, deg_k H' <= 780 (resultant degree bounds), minus the
# degrees of the divisor (378 in X, 360 in k). Output: data/cmod/C_<p>.bin, UInt32 array [j = X power 0..324][i = k power 0..420].
include(joinpath(@__DIR__, "modeval.jl"))

function read_forced(file)
    fs = Tuple{String,Int,Vector{Tuple{Int,Int,BigInt}}}[]
    lines = readlines(file); i = 1
    while i <= length(lines)
        w = split(lines[i]); nm = w[2]; m = parse(Int, w[3]); nt = parse(Int, w[4])
        terms = [(parse(Int, split(lines[i+q])[1]), parse(Int, split(lines[i+q])[2]), parse(BigInt, split(lines[i+q])[3])) for q in 1:nt]
        push!(fs, (nm, m, terms)); i += nt + 1
    end
    fs
end
# forced factor at k0 as X-coefficient vector mod p
function forced_at_k(terms, k0, p)
    dX = maximum(t[2] for t in terms)
    v = zeros(Int, dX + 1)
    for (ek, eX, cf) in terms
        v[eX+1] = addm(v[eX+1], mulm(Int(mod(cf, p)), powm(k0, ek, p), p), p)
    end
    v
end

# Newton interpolation on a grid with a precomputed table of inverse differences
function invtable(xs, p)
    n = length(xs)
    T = zeros(Int, n, n)
    for j in 2:n, i in j:n
        T[i, j] = invm(subm(xs[i], xs[i-j+1], p), p)
    end
    T
end
function interp_t(xs, ys, T, p)
    n = length(xs)
    c = copy(ys)
    for j in 2:n
        for i in n:-1:j
            c[i] = mulm(subm(c[i], c[i-1], p), T[i, j], p)
        end
    end
    poly = zeros(Int, n); poly[1] = c[n]; deg = 0
    for i in n-1:-1:1
        for d in deg:-1:0
            poly[d+2] = addm(poly[d+2], poly[d+1], p)
            poly[d+1] = mulm(poly[d+1], p - xs[i], p)
        end
        poly[1] = addm(poly[1], c[i], p)
        deg += 1
    end
    poly
end

function one_prime(cv, fs, p; NX = 325, NK = 421, CX = 5, CK = 6)
    xgrid = collect(2:(NX+CX+60))
    ks = Int[]; rows = Vector{Vector{Int}}()
    k0 = 2; Tx = invtable(xgrid[1:NX], p)
    while length(ks) < NK + CK
        k0 += 1
        Ek = at_k(cv.E, k0, p); Pk = at_k(cv.P, k0, p); Qk = at_k(cv.Q, k0, p)
        fv = [(forced_at_k(t, k0, p), m) for (nm, m, t) in fs if nm != "k"]
        kfac = powm(k0, 58, p)
        xs = Int[]; ys = Int[]
        for x0 in xgrid
            g = kfac
            for (v, m) in fv
                g = mulm(g, powm(hornerX(v, x0, p), m, p), p)
            end
            g == 0 && continue
            h = Hval(Ek, Pk, Qk, x0, p)
            h === nothing && continue
            push!(xs, x0); push!(ys, mulm(h, invm(g, p), p))
            length(xs) == NX + CX && break
        end
        length(xs) == NX + CX || continue
        cf = xs[1:NX] == xgrid[1:NX] ? interp_t(xs[1:NX], ys[1:NX], Tx, p) : interp(xs[1:NX], ys[1:NX], p)
        for q in NX+1:NX+CX
            hornerX(cf, xs[q], p) == ys[q] || error("X check failed at p=$p k0=$k0")
        end
        push!(ks, k0); push!(rows, cf)
    end
    Tk = invtable(ks[1:NK], p)
    C = zeros(UInt32, NK, NX)   # C[i+1, j+1] = coefficient of k^i X^j
    for j in 1:NX
        ys = [rows[q][j] for q in 1:NK+CK]
        cf = interp_t(ks[1:NK], ys[1:NK], Tk, p)
        for q in NK+1:NK+CK
            hornerX(cf, ks[q], p) == ys[q] || error("k check failed at p=$p j=$j")
        end
        C[:, j] = UInt32.(cf)
    end
    C
end

function primes_below(N, count)
    ps = Int[]; x = N
    while length(ps) < count
        x -= 1
        is_prime(ZZ(x)) && push!(ps, x)
    end
    ps
end

if abspath(PROGRAM_FILE) == @__FILE__
    first_idx = parse(Int, ARGS[1]); cnt = parse(Int, ARGS[2])
    cv, S, E, P, Q = make_curve()
    fs = read_forced(joinpath(@__DIR__, "..", "data", "forced.txt"))
    allp = primes_below(2^31, first_idx + cnt - 1)
    mkpath(joinpath(@__DIR__, "..", "data", "cmod"))
    for idx in first_idx:first_idx+cnt-1
        p = allp[idx]
        t0 = time()
        C = one_prime(cv, fs, p)
        open(joinpath(@__DIR__, "..", "data", "cmod", "C_$p.bin"), "w") do io
            write(io, C)
        end
        println("prime $idx p=$p time ", round(time() - t0, digits = 1), " C[0,0]=", C[1, 1], " C[420,324]=", C[421, 325]); flush(stdout)
    end
end
