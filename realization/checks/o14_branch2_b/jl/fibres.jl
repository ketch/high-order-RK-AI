# Hyperplane degrees d_I, flag charges m_I e_I, and a per-fibre accounting of the divisor of D_*
# on the regular curve, all modulo a prime p (labels [M]).
#  R_a(k) = Res_x(C, sum_{i in I} a_i v_i) at fixed x-degrees (29, 8), as a binary form of degree
#  790 = 48*8 + 29*14 in k. The fixed part J_I = gcd over three random a (with its order at k = oo);
#  d_I = 790 - deg J_I (moving degree).
#  For a place-set L (irreducible factor of a base polynomial mod p, or oo):
#   T(L)  = ord_L H - 10 ord_L R_1 - 5 ord_L R_5 - 45 ord_L J_12345  = sum over places of ord(D_*),
#   b_I(L) = ord_L J_I - ord_L J_12345 (singletons: R_i), m_I(L) by Moebius over supersets,
#   flag(L) = sum_{I containing 1 or 5} m_I(L) e_I.
# usage: julia fibres.jl p polyfile Hcoeffile basesfile seed
include("common_modp.jl")
using Random
const p = parse(Int, ARGS[1]); qs = readqpolys(ARGS[2]); Random.seed!(parse(Int, ARGS[5]))
const Cm = modmat(qs[1], p); const Vm = [modmat(qs[1+i], p) for i in 1:5]
F = GF(p); Rk, kk = polynomial_ring(F, "k"); Fx, X = polynomial_ring(F, "x")
const NF = 790
toF(n) = F(n)

function res_fixed(f, g, m, n)
    df = degree(f); dg = degree(g)
    if df < m && dg < n; return zero(F); end
    if df == m
        return leading_coefficient(f)^(n - dg) * resultant(f, g)       # Res_{m,n} = a_m^(n-dg) Res_{m,dg}
    else
        # f drops degree, g full: Res_{m,n}(f,g) = (-1)^(mn) Res_{n,m}(g,f)
        return (-1)^(m * n) * leading_coefficient(g)^(m - df) * resultant(g, f)
    end
end

function norm_poly(coefs::Vector{Int}, idx::Vector{Int})
    # Res_x(C, sum coefs[i] v_idx[i]) as polynomial in k, by interpolation at NF+1+20 points (checked)
    xs = elem_type(F)[]; ys = elem_type(F)[]
    for k0 in 1:(NF + 30)
        C0 = Fx([F(c) for c in evalk_int(Cm, k0, p)])
        G0 = sum(coefs[j] * Fx([F(c) for c in evalk_int(Vm[idx[j]], k0, p)]) for j in eachindex(idx))
        push!(xs, F(k0)); push!(ys, res_fixed(C0, G0, 29, 8))
    end
    P = interpolate(Rk, xs[1:NF+1], ys[1:NF+1])
    @assert all(P(xs[i]) == ys[i] for i in NF+2:length(xs)) "degree bound violated"
    P
end
ordinf(P, N) = N - degree(P)

# control of the moving-degree method on maps of known degree: (1 : x) has degree 48, (1 : k) degree 29
function ctrl_degree(which)
    Ps = []
    for _ in 1:3
        a1 = rand(1:p-1); a2 = rand(1:p-1)
        xs = elem_type(F)[]; ys = elem_type(F)[]
        N = which == :x ? 48 : 29 + 0   # formal degree in k of Res_x(C, a1 + a2 x) is 48*1; of Res_x(C, a1 + a2 k) is 48*0 + 29*1
        for k0 in 1:(N + 10)
            C0 = Fx([F(c) for c in evalk_int(Cm, k0, p)])
            G0 = which == :x ? Fx([F(a1), F(a2)]) : Fx([F(a1) + F(a2) * F(k0)])
            push!(xs, F(k0)); push!(ys, res_fixed(C0, G0, 29, which == :x ? 1 : 0))
        end
        P = interpolate(Rk, xs[1:N+1], ys[1:N+1]); @assert all(P(xs[i]) == ys[i] for i in N+2:length(xs))
        push!(Ps, (P, N))
    end
    g = reduce(gcd, [P for (P, N) in Ps]); oi = minimum(N - degree(P) for (P, N) in Ps)
    Ps[1][2] - degree(g) - oi
end
println("control: moving degree of (1:x) = ", ctrl_degree(:x), " (expect 48), of (1:k) = ", ctrl_degree(:k), " (expect 29)")
subsets = [I for r in 1:5 for I in collect(Iterators.filter(s -> length(s) == r, Iterators.map(b -> [i for i in 1:5 if (b >> (i - 1)) & 1 == 1], 1:31)))]
Jfix = Dict{Vector{Int},Any}()
dI = Dict{Vector{Int},Int}()
for I in subsets
    if length(I) == 1
        P = norm_poly([1], I)
        Jfix[I] = (P, ordinf(P, NF)); dI[I] = 0
        continue
    end
    Ps = [norm_poly([rand(1:p-1) for _ in I], I) for _ in 1:3]
    g = reduce(gcd, Ps)
    oi = minimum(ordinf(P, NF) for P in Ps)
    Jfix[I] = (g, oi)
    dI[I] = NF - degree(g) - oi
end
println("hyperplane degrees d_I (mod $p):")
for I in subsets; length(I) >= 2 && println("  d_", join(I), " = ", dI[I]); end
# e_I lower bounds (computed exactly in task23_weights.py)
eI = Dict([1,2]=>10,[1,3]=>5,[1,4]=>2,[1,5]=>0,[2,3]=>2,[2,4]=>0,[2,5]=>0,[3,4]=>1,[3,5]=>0,[4,5]=>9,
          [1,2,3]=>20,[1,2,4]=>15,[1,2,5]=>10,[1,3,4]=>12,[1,3,5]=>5,[1,4,5]=>10,[2,3,4]=>11,[2,3,5]=>5,
          [2,4,5]=>9,[3,4,5]=>18,[1,2,3,4]=>28,[1,2,3,5]=>20,[1,2,4,5]=>20,[1,3,4,5]=>20,[2,3,4,5]=>27,
          [1,2,3,4,5]=>45,[1]=>0,[2]=>0,[3]=>0,[4]=>0,[5]=>0)
function moebius(b::Dict)
    m = Dict{Vector{Int},Int}()
    for I in reverse(subsets)            # descending size
        m[I] = b[I] - sum((m[Jx] for Jx in subsets if length(Jx) > length(I) && issubset(I, Jx)); init=0)
    end
    m
end
bglob = Dict(I => 123 - dI[I] for I in subsets)
mglob = moebius(bglob)
flagtot = sum(mglob[I] * eI[I] for I in subsets if (1 in I || 5 in I) && length(I) < 5)
println("global m_I (nonzero, |I|<5):")
for I in subsets; (length(I) < 5 && mglob[I] != 0) && println("  m_", join(I), " = ", mglob[I], "   e = ", eI[I]); end
println("global flag charge sum m_I e_I = ", flagtot)
flush(stdout)

# ---------- per-fibre accounting ----------
Hc = [parse(Int, l) for l in eachline(ARGS[3])]
H = Rk([F(c) for c in Hc]); NH = 47400
R1 = Jfix[[1]][1]; R5 = Jfix[[5]][1]; J5 = Jfix[[1,2,3,4,5]][1]
function ordp(P, l)
    e = 0; Q = P
    while !iszero(Q)
        q, r = divrem(Q, l)
        iszero(r) || break
        e += 1; Q = q
    end
    e
end
basestr = [strip(s) for s in readlines(ARGS[4]) if !isempty(strip(s))]
Rq, aq = polynomial_ring(QQ, "a")
bases = Any[]
a = aq          # the base polynomials are written in the variable a
for s in basestr
    Lq = eval(Meta.parse(replace(s, "/" => "//")))
    Lp = Rk([F(ZZ(numerator(c)) * invmod(ZZ(denominator(c)), ZZ(p))) for c in coefficients(Lq)] |> v -> length(v) == 0 ? [F(0)] : v)
    push!(bases, (s, Lp))
end
println("\nper-fibre accounting (orders summed over the places of each base):")
Hrem = H; R1rem = R1; R5rem = R5
totT = 0; totflag = 0
rows = []
for (s, Lp) in vcat(bases, [("oo", nothing)])
    if Lp === nothing
        oH = ordinf(H, NH); o1 = ordinf(R1, NF); o5 = ordinf(R5, NF); oJ = Jfix[[1,2,3,4,5]][2]
        T = oH - 10 * o1 - 5 * o5 - 45 * oJ
        b = Dict(I => (length(I) == 1 ? ordinf(Jfix[I][1], NF) : Jfix[I][2]) - oJ for I in subsets)
        facs = [("oo", 1, oH, o1, o5, oJ, T, b)]
    else
        facs = []
        for (l, e) in factor(Lp)
            e == 1 || println("  warning: base $s not squarefree mod p")
            oH = ordp(H, l); o1 = ordp(R1, l); o5 = ordp(R5, l); oJ = ordp(J5, l)
            T = oH - 10 * o1 - 5 * o5 - 45 * oJ
            b = Dict(I => ordp(Jfix[I][1], l) - oJ for I in subsets)
            push!(facs, (string(l), degree(l), oH, o1, o5, oJ, T, b))
            global Hrem = divexact(Hrem, l^oH); global R1rem = divexact(R1rem, l^o1); global R5rem = divexact(R5rem, l^o5)
        end
    end
    Tsum = sum(f[2] * f[7] for f in facs)
    fl = sum(f[2] * sum(moebius(f[8])[I] * eI[I] for I in subsets if (1 in I || 5 in I) && length(I) < 5) for f in facs)
    global totT += Tsum; global totflag += fl
    println("  base ", rpad(s, 24), " T = ", lpad(Tsum, 5), "  flag charge = ", lpad(fl, 5), "  additional = ", lpad(Tsum - fl, 5),
            "   [per factor: ", join(["deg $(f[2]): ordH=$(f[3]) ordR1=$(f[4]) ordR5=$(f[5]) ordJ=$(f[6])" for f in facs], "; "), "]")
    flush(stdout)
end
println("total over bases: T = $totT, flag = $totflag, additional = $(totT - totflag)")
println("R1, R5 after removing all bases: degrees ", degree(R1rem), ", ", degree(R5rem), " (0 means every zero of v1, v5 lies over a listed base)")
# what remains of H: the rank-loss layer and the simple layer
sq = factor_squarefree(Hrem)
println("H after removing all bases: degree ", degree(Hrem), "; squarefree layers:")
for (f, e) in sq; println("  multiplicity ", e, ": degree ", degree(f), " -> T contribution ", e * degree(f)); end
println("budget: 45*123 = ", 45 * 123, ";  bases T + rest of H = ", totT + degree(Hrem))
# classify the irreducible factors of the higher layers of H outside the bases
for (f, e) in sq
    e == 1 && continue
    for (g, _) in factor(f)
        K, a = finite_field(g, "a")
        Kx, Xk = polynomial_ring(K, "x")
        C0 = Kx(evalk(Cm, a))
        vk = [evalk(Vm[i], a) for i in 1:5]
        info = String[]
        for x in roots(C0)
            fv = [Kx(vk[i])(x) for i in 1:5]
            m = cofactors_F(fv)
            if all(iszero, m)
                push!(info, "rank loss at a root x (v1,v5 nonzero: $(!iszero(fv[1]) && !iszero(fv[5])), simple on C: $(!iszero(derivative(C0)(x))))")
            end
        end
        println("  layer multiplicity $e, irreducible factor of degree $(degree(g)): ", isempty(info) ? "NO RANK LOSS FOUND" : join(info, "; "))
    end
end
