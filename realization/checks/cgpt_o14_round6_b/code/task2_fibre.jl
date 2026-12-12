# Checker B, round 6, task 2 (own code): the residue fibre a = a0 modulo p for I-beta / II-alpha.
# usage: julia task2_fibre.jl STATE p a0 TABLE IDMOD P0Q0 [nrandom]
#   TABLE: round-5 integer source table (export.py layout; we use C and, for comparison only, c, T, moments)
#   IDMOD: the identity reduced mod p (ureduce.c), P0Q0: numerators of P(0), Q(0) (p0q0_sympy.py)
include(joinpath(@__DIR__, "src6.jl"))
using Random

st = ARGS[1]; p = parse(Int, ARGS[2]); a0i = parse(Int, ARGS[3])
tablef = ARGS[4]; idmodf = ARGS[5]; p0q0f = ARGS[6]
nrand = length(ARGS) >= 7 ? parse(Int, ARGS[7]) : 3
F = GF(p)
KD, x = polynomial_ring(F, "D")
md = moment_data()
forms, Ipair = read_table(tablef)
# the table's inverse pairing equals ours
Mi = md[2]
println("table inverse pairing equals our six-moment inverse: ",
        all(QQ(Ipair[6*(r-1)+k][1], Ipair[6*(r-1)+k][2]) == Mi[r, k] for r in 1:6, k in 1:6))

# identity mod p
idl = readlines(idmodf)
length(idl) == 55 || error("identity rows")
Hc = parse.(Int, split(idl[1])); Uc = [parse.(Int, split(idl[j+1])) for j in 1:54]
evp(cs, a) = (r = zero(F); for k in length(cs):-1:1; r = r * a + F(cs[k]); end; r)

function run_fibre(av; verbose = true)
    out = Dict{String,Any}()
    Cf = form_at_a(forms[1], av, KD)
    out["deg C"] = degree(Cf)
    out["squarefree"] = degree(gcd(Cf, derivative(Cf))) == 0
    (degree(Cf) == 54 && out["squarefree"]) || return out
    A, pr = residue_ring(KD, Cf)
    Dv = pr(x); aA = A(av)
    T, s, be, n = source6(st, aA, Dv)
    P, Q = scale_polys(Dv, T, s, be, n, md)
    inv(P[7]); out["P leading coefficient unit (degree 6 at every node)"] = true
    out["P constant coefficient unit"] = try inv(P[1]); true catch; false end
    c = scale_root(P, Q)
    out["scale gcd linear at every node"] = true
    # comparison with the round-5 table (c = U/V, T = t/u, moments n_1..n_6 up to a common factor)
    tab = [pr(form_at_a(forms[k], av, KD)) for k in 2:11]
    ctab = tab[1] * inv(tab[2]); Ttab = tab[3] * inv(tab[4])
    out["c equals table U/V"] = c == ctab
    out["T equals table t/u"] = T == Ttab
    out["moments proportional to table"] = all(n[j] * tab[5] == tab[4+j] * n[1] for j in 1:6)
    f = f_from(c, n, md)
    y = 1 - c * Dv; z = 1 - c * T
    u, E = local_identity_residual(f, s, be, y, z)
    out["local identity (D_y+1)(D_z f + s f) = beta f"] = all(iszero, E)
    op = opposite(f, u)
    out["membership S g in plane"] = op.memb
    out["pivot columns"] = op.fr
    tau = op.tau
    gt = gcd(lift(tau), Cf)
    out["deg gcd(C, tau)"] = degree(gt)
    # identity tau U = H C_D in the fibre algebra
    Hv = evp(Hc, av)
    Up = sum(evp(Uc[j+1], av) * x^j for j in 0:53)
    out["H(a0) mod p"] = Hv
    out["identity tau*U == H*C_D in the fibre algebra"] = tau * pr(Up) == Hv * pr(derivative(Cf))
    out["deg gcd(C, U(a0,.))"] = degree(gcd(Cf, Up))
    return out, gt, Cf, Up, c, tau, A, pr
end

# ---- controls: random fibres (identity must hold; validates our tau against the identity) ----
rng = MersenneTwister(20261212)
let k = 0, tries = 0
    while k < nrand && tries < 20
        tries += 1
        av = F(rand(rng, 2:p-1))
        r = try run_fibre(av) catch err; println("random a = ", av, ": failed ", first(sprint(showerror, err), 80)); continue end
        r isa Dict && continue
        o = r[1]
        println("control: random a = ", av, ": deg gcd(C,tau) = ", o["deg gcd(C, tau)"], ", identity holds: ",
                o["identity tau*U == H*C_D in the fibre algebra"], ", H(a) = ", o["H(a0) mod p"],
                ", local identity ", o["local identity (D_y+1)(D_z f + s f) = beta f"], ", table agreement ",
                (o["c equals table U/V"], o["T equals table t/u"], o["moments proportional to table"]))
        k += 1
    end
end
flush(stdout)

# ---- the residue fibre ----
av = F(a0i)
o, gt, Cf, Up, cA, tauA, A, pr = run_fibre(av)
println("\n=== ", st, " residue fibre p = ", p, ", a = ", a0i)
for kk in sort(collect(keys(o)))
    println("  ", kk, ": ", o[kk])
end
gtm = divexact(gt, leading_coefficient(gt))
D0 = -coeff(gtm, 0)
println("  the unique trace zero: D = ", D0, " (gcd ", gtm, ")")
cU = divexact(Cf, gcd(Cf, Up))
println("  C / gcd(C, U(a0,.)) = ", divexact(cU, leading_coefficient(cU)), "  (the node where U(a0,.) does not vanish)")
c0 = evaluate(lift(cA), D0)
println("  scale c at that node: ", c0)
flush(stdout)

# ---- the point (a0, D0) over F_p: scale gcd, then both eigenline assignments and the opposite tests ----
Dp = F(D0)
T, s, be, n = source6(st, av, Dp)
P, Q = scale_polys(Dp, T, s, be, n, md)
Fc, cv = polynomial_ring(F, "c")
Pp = sum(P[k] * cv^(k - 1) for k in 1:7); Qp = sum(Q[k] * cv^(k - 1) for k in 1:8)
gq = gcd(Pp, Qp)
println("  at the point: deg P = ", degree(Pp), ", gcd(P,Q) = ", gq)
c = -coeff(gq, 0) // coeff(gq, 1)
f = f_from(c, n, md)
y = 1 - c * Dp; z = 1 - c * T
u, E = local_identity_residual(f, s, be, y, z)
op = opposite(f, u)
println("  local identity ", all(iszero, E), ", membership ", op.memb, ", tau = ", op.tau, ", tr(S) = ", op.tt)
w = op.bb * inv(op.tt)
L = op.L; g = op.g
Yd = L[1, 1] + L[2, 2] - w
println("  eigenvalues: simple-node candidate w = tr(LS)/tr(S) = ", w, ", other = ", Yd, ", distinct ", w != Yd)

# opening-test controls (planted and random) for I-beta and II-alpha
for st2 in ("Ib", "IIa")
    okp = true; okr = true
    for t in 1:5
        m = opening_control(st2, F, F(rand(rng, 2:p-1)), F(rand(rng, 2:p-1)), F(rand(rng, 1:p-1)), F(rand(rng, 1:p-1)))
        okp &= opening_test(st2, m).survives === true
        mr = [F(rand(rng, 1:p-1)) for _ in 1:6]
        okr &= opening_test(st2, mr).survives === false
    end
    println("  ", st2, " opening test: finds 5/5 planted openings ", okp, "; rejects 5/5 random moment vectors ", okr)
end
let okp = true
    for t in 1:5
        m = iib_control(F, F(rand(rng, 2:p-1)), F(rand(rng, 2:p-1)), F(rand(rng, 2:p-1)), F(rand(rng, 1:p-1)))
        okp &= iib_test(m).survives
    end
    println("  II-beta opening test: finds 5/5 planted openings ", okp)
end

for (mus, mud) in ((w, Yd), (Yd, w))
    M = L - [mus zero(F); zero(F) mus]
    es = iszero(M[2, 1]) && iszero(M[1, 1]) ? [M[2, 2], -M[1, 2]] : [M[2, 1], -M[1, 1]]
    Md = L - [mud zero(F); zero(F) mud]
    ed = iszero(Md[2, 1]) && iszero(Md[1, 1]) ? [Md[2, 2], -Md[1, 2]] : [Md[2, 1], -Md[1, 1]]
    evs_ok = iszero(es[1] * M[1, 1] + es[2] * M[2, 1]) && iszero(es[1] * M[1, 2] + es[2] * M[2, 2]) && !all(iszero, es)
    gs = padd(pscal(es[1], g[1]), pscal(es[2], g[2]))
    w1 = Dop(mus, gs)
    xx = [w1[op.fr[1]+1], w1[op.fr[2]+1]]
    memb1 = all(iszero, psub(w1, padd(pscal(xx[1], g[1]), pscal(xx[2], g[2]))))
    dd = es[1] * (-ed[2]) - (-ed[1]) * es[2]
    sp_ = (-xx[1] * (-ed[2]) - (-ed[1]) * (-xx[2])) // dd
    vp = padd(w1, pscal(sp_, gs))
    rhs = padd(Dop(mud, vp), vp)
    bp = rhs[2] // gs[2]
    scal = all(iszero, psub(rhs, pscal(bp, gs)))
    joint = all(iszero, [Bpair(op_(a), d) for a in (f, u) for d in (gs, vp) for op_ in (identity, tmul, pJ)])
    mopp = [Bmono(pJ(gs), j) for j in 1:6]
    tb = opening_test("Ib", mopp); ta = opening_test("IIa", mopp)
    println("  assignment simple node ", mus == w ? "w" : "other", ": eigenvector ok ", evs_ok, ", D_mu g in plane ", memb1,
            ", twelve joint moments ", joint, ", opposite scalar rows ", scal)
    println("     I-beta opening survives: ", tb.survives, " (candidate degree ", get(tb, :deg_candidates, "-"), ")",
            "; II-alpha opening survives: ", ta.survives, " (candidate degree ", get(ta, :deg_candidates, "-"), ")")
    println("     II-beta (own test): ", iib_test(mopp), "; r,q: ", iib_rq(mopp))
end
flush(stdout)

# ---- zero-scale factors R_d (d >= 9): exclusion at a residue place (fibre.py "omit" step, own code) ----
function readP0Q0(path)
    ls = readlines(path); pos = 1; res = Dict{String,Any}()
    for _ in 1:2
        nm, cnt = split(ls[pos]); pos += 1
        terms = Tuple{Int,Int,BigInt}[]
        for _ in 1:parse(Int, cnt)
            i, j, cf = split(ls[pos]); pos += 1
            push!(terms, (parse(Int, i), parse(Int, j), parse(BigInt, cf)))
        end
        res[nm] = terms
    end
    res
end
P0Q0 = readP0Q0(p0q0f)
atp(terms, a, Kx) = (r = zero(Kx); X = gen(Kx); K = base_ring(Kx); for (i, j, cf) in terms; r += K(cf) * a^i * X^j; end; r)
cands = [parse.(BigInt, split(l)) for l in readlines(joinpath(@__DIR__, "..", "data", "candidates_" * st * ".txt"))]
for Rd in cands
    d = length(Rd) - 1
    d >= 9 || continue
    done = false
    for q in 2003:5000
        Nemo.is_prime(q) || continue
        Fq = GF(q); Kq, xq = polynomial_ring(Fq, "D")
        Rq = sum(Fq(Rd[k]) * xq^(k - 1) for k in 1:length(Rd))
        degree(Rq) == d || continue
        for (fr, e) in factor(Rq)
            (degree(fr) == 1 && e == 1) || continue
            ar = -coeff(fr, 0) // coeff(fr, 1)
            Cq = form_at_a(forms[1], ar, Kq)
            degree(Cq) == 54 || continue
            G = gcd(atp(P0Q0["P0"], ar, Kq), atp(P0Q0["Q0"], ar, Kq))
            degree(G) == 1 || continue
            mult = 0; Cr = Cq
            while iszero(rem(Cr, G)); Cr = divexact(Cr, G); mult += 1; end
            (degree(gcd(Cr, derivative(Cr))) == 0 && degree(gcd(Cr, G)) == 0) || continue
            # common scale at the node: expect c^mult
            DG = -coeff(G, 0) // coeff(G, 1)
            Pn = Qn = nothing
            try
                Tn, sn, ben, nn_ = source6(st, ar, DG)
                Pn, Qn = scale_polys(DG, Tn, sn, ben, nn_, md)
            catch err
                println("  R_", d, " at (", q, ", ", ar, "): node source failed: ", first(sprint(showerror, err), 60)); continue
            end
            Fcq, cq = polynomial_ring(Fq, "c")
            gn = gcd(sum(Pn[k] * cq^(k - 1) for k in 1:7), sum(Qn[k] * cq^(k - 1) for k in 1:8))
            r = try
                A2, pr2 = residue_ring(Kq, Cr)
                Dv = pr2(xq)
                T2, s2, be2, n2 = source6(st, A2(ar), Dv)
                P2, Q2 = scale_polys(Dv, T2, s2, be2, n2, md)
                inv(P2[7])
                c2 = scale_root(P2, Q2)
                f2 = f_from(c2, n2, md)
                u2, E2 = local_identity_residual(f2, s2, be2, 1 - c2 * Dv, 1 - c2 * T2)
                op2 = opposite(f2, u2)
                (all(iszero, E2), op2.memb, degree(gcd(lift(op2.tau), Cr)))
            catch err
                println("  R_", d, " at (", q, ", ", ar, "): remaining algebra failed: ", first(sprint(showerror, err), 60)); continue
            end
            println("  R_", d, " place (p, a) = (", q, ", ", ar, "): node D = ", DG, " multiplicity in C ", mult,
                    ", common scale gcd at the node ", gn, "; remaining degree ", degree(Cr),
                    " squarefree, coprime to G; local identity ", r[1], ", membership ", r[2], ", trace zeros ", r[3])
            done = true; break
        end
        done && break
    end
    done || println("  R_", d, ": no suitable place found")
end
