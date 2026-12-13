# Check B, round 10 (own code): the same local data as branch10.jl, but over F_p, at F_p-rational points of the
# moving curve C(k, X) (reduction of our exact curve modulo p). Used to sample the large families whose residue
# fields are too big for exact series (transverse centres, moment charts, recurrences, ordinary poles). [M]
# Tree: puiseux.jl (check B, round 8) with an F_p method for `extend` (only F_p-rational edge roots are followed).
#
# usage: modbranch.jl P POINTFILE
#   POINTFILE lines: "label kspec xspec S [cap]"   kspec, xspec = "inf" or an integer residue mod P
# ENV: SERIES (relative precisions, default "24,48"), SCAP
include(joinpath(@__DIR__, "loadC.jl"))
include(joinpath(@__DIR__, "puiseux.jl"))
include(joinpath(@__DIR__, "branchseries.jl"))
include(joinpath(@__DIR__, "setup10.jl"))
const PP = parse(Int, ARGS[1])
const KF = Nemo.Native.GF(PP)
# F_p versions of the field routines used by puiseux.jl and branchseries.jl
const MAXMULT = Ref(10^9)    # follow only edge roots of multiplicity <= MAXMULT (per point, 6th field of the point file)
function extend(K::Nemo.fpField, phi)
    out = []
    for (f, mu) in factor(phi)
        degree(f) == 1 || continue
        mu <= MAXMULT[] || continue
        push!(out, (K, identity, -coeff(f, 0) * inv(coeff(f, 1)), mu))
    end
    out
end
roots_in(K::Nemo.fpField, phi) = [-coeff(f, 0) * inv(coeff(f, 1)) for (f, mu) in factor(phi) if degree(f) == 1]
toK(K, q) = K(numerator(q)) * inv(K(denominator(q)))
Cint = loadC()
KFx, xk = polynomial_ring(KF, "x")
colsp = [KFx([KF(Cint[i, j]) for i in 1:421]) for j in 1:325]
B = build()
coefD(p, i) = (q = zero(RR); for (cf, ex) in zip(coefficients(p), exponent_vectors(p)); ex[3] == i && (q += cf * kk^ex[1] * XX^ex[2]); end; q)
E3poly = divexact(coefD(B.E, 3), B.gE)
npoly = B.n; upoly = B.u
deltapoly = kk * (6 * XX^2 - 15 * XX + 10) - 4 * XX^3 + 9 * XX^2 - 5 * XX
function evalp(p, k, X, Dv)
    R = parent(k); acc = zero(R)
    kp = Dict{Int,Any}(0 => one(R)); xp = Dict{Int,Any}(0 => one(R)); dp = Dict{Int,Any}(0 => one(R))
    pw(d, x, e) = get!(d, e) do; x^e; end
    for (cf, ex) in zip(coefficients(p), exponent_vectors(p))
        acc += psconst(R, toK(R.base, cf)) * pw(kp, k, ex[1]) * pw(xp, X, ex[2]) * pw(dp, Dv, ex[3])
    end
    acc
end
const A6 = [54, -675, 3300, -7425, 7722, -3003]
const G6 = [54 * A6[j] + (j + 1) * (j < 6 ? A6[j+1] : 0) for j in 1:6]
vv(x) = isempty(x.c) ? typemax(Int) : x.v
function psdet(Min)
    M = copy(Min); n = size(M, 1); d = one(M[1, 1]); sgn = 1
    for col in 1:n
        best = (typemax(Int), 0, 0)
        for r in col:n, c in col:n
            vv(M[r, c]) < best[1] && (best = (vv(M[r, c]), r, c))
        end
        best[1] == typemax(Int) && return nothing
        _, r0, c0 = best
        if r0 != col; M[col, :], M[r0, :] = M[r0, :], M[col, :]; sgn = -sgn; end
        if c0 != col; M[:, col], M[:, c0] = M[:, c0], M[:, col]; sgn = -sgn; end
        p = M[col, col]; d = d * p; ip = inv(p)
        for r in col+1:n
            f = M[r, col] * ip
            for c in col+1:n; M[r, c] = M[r, c] - f * M[col, c]; end
        end
    end
    sgn == 1 ? d : -d
end
function hdet(n, c, T)
    U = [c^(j - 1) * n[j] for j in 1:6]
    U0 = sum(A6[j] * U[j] for j in 1:6)
    M = [j * c * T * (j == 1 ? U0 : U[j-1]) - j * U[j] for j in 1:6]
    M0 = sum(A6[j] * M[j] for j in 1:6)
    ell(V, V0) = [j * (j == 1 ? V0 : V[j-1]) for j in 1:6]
    Hop(V, V0) = [j == 1 ? sum(G6[i] * V[i] for i in 1:6) : (j == 2 ? 2 * V0 : j * (j - 1) * V[j-2]) for j in 1:6]
    rows = [U, M, ell(U, U0), ell(M, M0), Hop(U, U0), Hop(M, M0)]
    psdet([rows[r][j] for r in 1:6, j in 1:6])
end
lv(x) = x === nothing ? "undet" : (isempty(x.c) ? ">=$(absprec(x))" : string(x.v))
coefstr(x, m) = join([string(coef(x, i)) for i in x.v:min(x.v + m - 1, absprec(x) - 1)], ",")

function runpoint(label, kspec, xspec, S; cap = 10^9)
    isinf = kspec == "inf"
    k0 = isinf ? KF(0) : KF(parse(BigInt, kspec))
    KE = Vector{Vector{elem_type(KF)}}(undef, 325)
    for j in 1:325
        if isinf
            KE[j] = [coeff(colsp[j], 420 - l) for l in 0:S-1]
        else
            sh = colsp[j](xk + k0)
            KE[j] = [coeff(sh, l) for l in 0:S-1]
        end
    end
    Ky, Y = polynomial_ring(KF, "Y")
    fib = sum(KE[j][1] * Y^(j - 1) for j in 1:325)
    xstar = xspec == "inf" ? :inf : KF(parse(BigInt, xspec))
    mu = 0
    if xstar === :inf
        mu = 324 - degree(fib)
    else
        f = fib
        while true
            q, r = divrem(f, Y - xstar); iszero(r) || break; f = q; mu += 1
        end
    end
    println("[$label] p=$PP k*=$kspec X*=$xspec: fibre degree $(degree(fib)), multiplicity of X* $mu")
    mu >= 1 || (println("[$label] X* NOT ON THE FIBRE"); return)
    G = [zero(KF) for _ in 1:S, _ in 1:325]
    for l in 0:S-1
        row = Ky([KE[j][l+1] for j in 1:325])
        if xstar === :inf
            for j in 0:324; G[l+1, j+1] = coeff(row, 324 - j); end
        else
            sh = row(Y + xstar)
            for j in 0:324; G[l+1, j+1] = coeff(sh, j); end
        end
    end
    nd = Node(KF, G, S, Step[], "", [k0, xstar])
    empty!(PRUNED)
    leaves = expand(nd; log = devnull)
    PRECS = [parse(Int, x) for x in split(get(ENV, "SERIES", "24,48"), ",")]
    nl = 0
    for lf in leaves
        nl += 1; nl > cap && break
        E = prod(s.e for s in lf.path; init = 1)
        done = false
        for prec in PRECS
            t1 = time()
            local R, k, X, found
            try
                R, k, X, P, Aa = branch_kX(lf, isinf ? "inf" : "fin", prec)
                found = branch_source(R, k, X)
            catch err
                println("  [$label] leaf", lf.desc, ": failed at precision $prec: ", sprint(showerror, err)); continue
            end
            if length(found) != 1
                println("  [$label] leaf", lf.desc, ": ", length(found), " source solutions at precision $prec"); continue
            end
            f = found[1]
            local tau, h, nprim, E3v, uv, dl, Eok
            try
                nprim = [evalp(npoly[j], k, X, one(R)) for j in 1:6]
                E3v = evalp(E3poly, k, X, one(R)); uv = evalp(upoly, k, X, f.D); dl = evalp(deltapoly, k, X, one(R))
                h = hdet(nprim, f.c, f.T)
                sp = source_point(k, X, f.D, f.T, f.s, f.be, f.c, MD; want_op = false)
                Eok = all(x -> isempty(x.c), sp.E)
                tau, _ = tau_ps(sp.f, sp.u)
            catch err
                println("  [$label] leaf", lf.desc, ": evaluation failed at precision $prec: ", sprint(showerror, err)); continue
            end
            ok = Eok && h !== nothing && !isempty(h.c) && !isempty(tau.c)
            mmin = minimum(vv(f.c^(j - 1) * nprim[j]) for j in 1:6)
            println("RESULT [$label] leaf:", lf.desc, " | e=$E | prec $prec | vals X E3 n6 D u T c s beta delta: ",
                    join([lv(X), lv(E3v), lv(nprim[6]), lv(f.D), lv(uv), lv(f.T), lv(f.c), lv(f.s), lv(f.be), lv(dl)], " "),
                    " | m $mmin | v(h) ", lv(h), " | v(tau) ", lv(tau), " | X: ", coefstr(X, 3), " | k: ", coefstr(k, 2),
                    " | identity ok $Eok | ", round(time() - t1, digits = 1), " s")
            flush(stdout)
            ok && (done = true; break)
        end
        done || println("RESULT [$label] leaf:", lf.desc, " | e=$E | NOT DETERMINED")
    end
    println("[$label] leaves: $(length(leaves))")
end
for line in eachline(ARGS[2])
    s = split(line)
    (isempty(s) || startswith(s[1], "#")) && continue
    MAXMULT[] = length(s) >= 6 ? parse(Int, s[6]) : 10^9
    try
        runpoint(s[1], s[2], s[3], parse(Int, s[4]); cap = length(s) >= 5 ? parse(Int, s[5]) : 10^9)
    catch err
        println("[$(s[1])] ERROR: ", sprint(showerror, err))
    end
    flush(stdout)
end
