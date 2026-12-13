# Q17: exact Res_D(C, C_D) of the I-beta / II-alpha source curve C(a, D) (bidegree (90, 54)) at the
# prescribed degrees 54 and 53, by evaluation/interpolation modulo 31-bit primes and CRT with a proved
# coefficient bound. Own code (plain Julia integer arithmetic; Nemo only for the final big integers).
#
# Bound: for |a| = 1 Hadamard's inequality on the 107 x 107 Sylvester matrix gives
# |R(a)| <= ||C(a,.)||_2^53 ||C_D(a,.)||_2^54 <= ||C||_1^53 ||C_D||_1^54, and every coefficient of R is
# bounded by max_{|a|=1} |R(a)| (Cauchy). We require prod p > 2 * that bound.
#
# usage: julia disc_crt.jl residues STATE CURVE OUTDIR K0 K1     (primes with index K0..K1-1)
#        julia disc_crt.jl crt STATE CURVE OUTDIR NPRIMES
using Nemo
const NPTS = 9631           # degree bound 107 * 90 = 9630
const OFF = 1000003         # evaluation points OFF, OFF+1, ... (away from the small rational roots of the leading coefficient)
const MAXA = 90; const MAXD = 54

function read_curve_arrays(path)
    c = zeros(BigInt, MAXA + 1, MAXD + 1)   # c[i+1, j+1] = coefficient of a^i D^j
    for l in eachline(path)
        w = split(l)
        c[parse(Int, w[1]) + 1, parse(Int, w[2]) + 1] = parse(BigInt, w[3])
    end
    cd = zeros(BigInt, MAXA + 1, MAXD)       # C_D
    for i in 0:MAXA, j in 1:MAXD
        cd[i + 1, j] = j * c[i + 1, j + 1]
    end
    return c, cd
end

function primes_below(start, count)
    ps = Int[]
    q = start
    while length(ps) < count
        q -= 1
        isodd(q) || continue
        isp = true
        r = isqrt(q)
        k = 3
        while k <= r
            if q % k == 0; isp = false; break; end
            k += 2
        end
        isp && push!(ps, q)
    end
    return ps
end
const PRIMES = primes_below(2^31, 2000)

@inline mulm(a::UInt64, b::UInt64, p::UInt64) = (a * b) % p
@inline addm(a::UInt64, b::UInt64, p::UInt64) = (s = a + b; s >= p ? s - p : s)
@inline subm(a::UInt64, b::UInt64, p::UInt64) = (a >= b ? a - b : a + p - b)
function powm(a::UInt64, e::Int, p::UInt64)
    r = UInt64(1); b = a
    while e > 0
        if isodd(e); r = mulm(r, b, p); end
        b = mulm(b, b, p); e >>= 1
    end
    return r
end
invm(a::UInt64, p::UInt64) = (a == 0 && error("inverse of 0"); powm(a, Int(p) - 2, p))

# resultant of f (degree df, f[df+1] != 0) and g (any, given by its true coefficients) mod p
function resmod(f::Vector{UInt64}, g::Vector{UInt64}, p::UInt64)
    f = copy(f); g = copy(g)
    trimv!(v) = (while length(v) > 0 && v[end] == 0; pop!(v); end; v)
    trimv!(f); trimv!(g)
    (isempty(f) || isempty(g)) && return UInt64(0)
    res = UInt64(1)
    while true
        df = length(f) - 1; dg = length(g) - 1
        dg == 0 && return mulm(res, powm(g[1], df, p), p)
        df == 0 && return mulm(res, powm(f[1], dg, p), p)
        if df < dg
            # res(f, g) = (-1)^{df dg} res(g, f)
            if isodd(df * dg); res = (p - res) % p; end
            f, g = g, f
            continue
        end
        # r = f mod g; res(f, g) = (-1)^{df dg} lc(g)^{df - dr} res(g, r)
        lg = g[end]; ilg = invm(lg, p)
        r = copy(f)
        for k in df:-1:dg
            q = mulm(r[k + 1], ilg, p)
            q == 0 && continue
            for l in 0:dg
                r[k - dg + l + 1] = subm(r[k - dg + l + 1], mulm(q, g[l + 1], p), p)
            end
        end
        resize!(r, dg); trimv!(r)
        isempty(r) && return UInt64(0)
        dr = length(r) - 1
        if isodd(df * dg); res = (p - res) % p; end
        res = mulm(res, powm(lg, df - dr, p), p)
        f, g = g, r
    end
end

function residues_for_prime(c, cd, p::Int)
    P = UInt64(p)
    cm = [UInt64(mod(c[i, j], p)) for i in 1:(MAXA + 1), j in 1:(MAXD + 1)]
    cdm = [UInt64(mod(cd[i, j], p)) for i in 1:(MAXA + 1), j in 1:MAXD]
    xs = UInt64.(OFF:(OFF + NPTS - 1))
    ys = zeros(UInt64, NPTS)
    f = zeros(UInt64, MAXD + 1); g = zeros(UInt64, MAXD)
    for (k, x) in enumerate(xs)
        for j in 1:(MAXD + 1)
            v = UInt64(0)
            for i in (MAXA + 1):-1:1
                v = addm(mulm(v, x, P), cm[i, j], P)
            end
            f[j] = v
        end
        f[end] == 0 && return nothing     # leading coefficient vanishes at this point: skip this prime
        for j in 1:MAXD
            v = UInt64(0)
            for i in (MAXA + 1):-1:1
                v = addm(mulm(v, x, P), cdm[i, j], P)
            end
            g[j] = v
        end
        g[end] == 0 && return nothing
        ys[k] = resmod(f, g, P)
    end
    # Newton interpolation at OFF, OFF+1, ...: divided differences with denominators j
    dd = copy(ys)
    invs = [invm(UInt64(j), P) for j in 1:NPTS]
    for j in 1:(NPTS - 1)
        ij = invs[j]
        for i in NPTS:-1:(j + 1)
            dd[i] = mulm(subm(dd[i], dd[i - 1], P), ij, P)
        end
    end
    # convert Newton form sum dd[k] prod_{l<k} (a - l) to monomial coefficients
    coef = zeros(UInt64, NPTS)
    coef[1] = dd[NPTS]
    deg = 0
    for k in (NPTS - 1):-1:1
        # coef = coef * (a - (k-1)) + dd[k]
        xk = UInt64(OFF + k - 1)
        for l in (deg + 2):-1:2
            coef[l] = subm(coef[l - 1], mulm(coef[l], xk, P), P)
        end
        coef[1] = subm(UInt64(0), mulm(coef[1], xk, P), P)
        deg += 1
        coef[1] = addm(coef[1], dd[k], P)
    end
    return coef
end

function bound_bits(c, cd)
    n1 = sum(abs.(c)); n2 = sum(abs.(cd))
    return 53 * log2(BigFloat(n1)) + 54 * log2(BigFloat(n2)) + 1   # bits of 2 * bound
end

function do_crt(state, c, cd, outdir)
    nb = bound_bits(c, cd)
    println("bits of 2 * coefficient bound: ", Float64(nb))
    files = [(p, joinpath(outdir, "res_$(state)_$(p).bin")) for p in PRIMES if isfile(joinpath(outdir, "res_$(state)_$(p).bin"))]
    # use primes until the product exceeds the bound; keep the rest for validation
    used = Tuple{Int,String}[]; logm = 0.0
    for (p, fn) in files
        logm >= nb + 1 && break
        push!(used, (p, fn)); logm += log2(p)
    end
    logm >= nb + 1 || error("not enough primes: have $(logm) bits, need $(Float64(nb))")
    println("using ", length(used), " primes (", round(logm, digits = 1), " bits)")
    # product-tree CRT over ZZ, coefficientwise
    vals = [ZZ.(read(fn, NPTS * 4) |> x -> reinterpret(UInt32, x)) for (p, fn) in used]
    mods = [ZZ(p) for (p, fn) in used]
    while length(mods) > 1
        nv = []; nm = ZZRingElem[]
        for k in 1:2:length(mods)
            if k == length(mods)
                push!(nv, vals[k]); push!(nm, mods[k]); continue
            end
            m1, m2 = mods[k], mods[k + 1]
            i1 = invmod(m1, m2)
            v = [vals[k][l] + m1 * mod((vals[k + 1][l] - vals[k][l]) * i1, m2) for l in 1:NPTS]
            push!(nv, v); push!(nm, m1 * m2)
        end
        vals = nv; mods = nm
    end
    M = mods[1]; half = div(M, 2)
    R = [x > half ? x - M : x for x in vals[1]]
    Zx, x = polynomial_ring(ZZ, "a")
    Rp = Zx(R)
    println("Res_D(C, C_D): degree ", degree(Rp), ", content ", content(Rp), ", max coefficient bits ", maximum(nbits(z) for z in R))
    # validation at unused primes: residues must agree
    for (p, fn) in files[(length(used) + 1):end]
        r = reinterpret(UInt32, read(fn, NPTS * 4))
        ok = all(mod(R[l], p) == r[l] for l in 1:NPTS)
        println("validation at unused prime ", p, ": ", ok ? "agrees" : "DISAGREES")
    end
    open(joinpath(outdir, "disc_$(state).txt"), "w") do io
        for z in R
            println(io, z)
        end
    end
end

mode = ARGS[1]; state = ARGS[2]; curve = ARGS[3]; outdir = ARGS[4]
c, cd = read_curve_arrays(curve)
mkpath(outdir)
if mode == "residues"
    k0 = parse(Int, ARGS[5]); k1 = parse(Int, ARGS[6])
    for k in k0:(k1 - 1)
        p = PRIMES[k + 1]
        fn = joinpath(outdir, "res_$(state)_$(p).bin")
        isfile(fn) && continue
        t0 = time()
        r = residues_for_prime(c, cd, p)
        if r === nothing
            println("prime ", p, " skipped (leading coefficient vanishes at an evaluation point)")
            continue
        end
        open(fn * ".tmp", "w") do io
            write(io, UInt32.(r))
        end
        mv(fn * ".tmp", fn)
        println("prime ", p, " done in ", round(time() - t0, digits = 2), " s")
        flush(stdout)
    end
elseif mode == "crt"
    do_crt(state, c, cd, outdir)
end
