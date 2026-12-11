# run.jl MODE ...   (check A of branch 1, order 14 with 24 stages; see CHECK.md)
#   setup                      parse Gr (b1_Ip_redGB.txt), build O, border normal forms, M_Y, M_c, M_b;
#                              writes struct.jls
#   commute                    exact test M_i M_j = M_j M_i (all pairs, all columns)
#   gens                       exact phi(f) for f = W, D, E (b1_polys.txt), R1 (R1_Q.txt), the 96 Gr elements
#   cert ORDER R N             exact phi(e^R m^N); ORDER = me (m first, then e) or em (e first)
#   s0 I1 I2 ...               exact phi(S0[i]) for the listed elements of S0 (b1_Ip_dehom.txt)
#   pert R N                   as cert me R N with e replaced by e + 1 (negative control)
include(joinpath(@__DIR__, "bbcert.jl"))
using .BB, Serialization, Printf

const T0 = time()
logm(a...) = (print(@sprintf("%9.1f ", time() - T0)); println(a...); flush(stdout))

readpolys(fn, names = ("W", "Ds", "Es")) = Dict(split(l)[1] => BB.parse_poly(join(split(l)[2:end], "")) for l in eachline(fn) if !isempty(strip(l)) && split(l)[1] in names)

function load_e()
    e = [parse(BigInt, x) for x in split(read("b1_e.txt", String))]
    # ascending coefficients: e(5) = e(6) = 0 (factors b-5, b-6, NOTES item 3)
    ev(x) = foldr((c, acc) -> c + x * acc, e; init = big(0))
    logm("e: degree ", length(e) - 1, ", e(5) = ", ev(big(5)), ", e(6) = ", ev(big(6)),
         ", e(7) == 0: ", iszero(ev(big(7))))
    (iszero(ev(big(5))) && iszero(ev(big(6)))) || error("coefficient order of e not as assumed")
    e
end

function load_m()
    P = readpolys("b1_polys.txt")
    D = P["Ds"]
    maximum(k[1] for k in keys(D)) == 3 || error("D not cubic in Y")
    lcD = Dict((0, k[2], k[3]) => c for (k, c) in D if k[1] == 3)
    auth = BB.parse_poly(read("lcD.txt", String))
    logm("lc_Y(D) from b1_polys.txt equals author's lcD.txt: ", lcD == auth, " (", length(lcD), " terms)")
    lcD
end

function times_m(S, lcD, v)
    n = length(S.O)
    v1 = BB.apply_poly(S, lcD, v)            # lc_Y(D) v
    v2 = BB.apply(S.ops[2], v1)              # c
    v3 = BB.apply(S.ops[1], v2)              # Y
    BB.lincomb([big(1), big(-1)], [BB.apply(S.ops[1], v3), BB.apply(S.ops[2], v3)], n)   # (Y - c)
end

stat(v) = "nonzero coords $(BB.nnz(v)), max numerator bits $(BB.maxbits(v)), denominator bits $(ndigits(v.den, base = 2))"

function main()
mode = ARGS[1]
if mode == "setup"
    txt = read("b1_Ip_redGB.txt", String)
    parts = split(strip(txt), ',')
    logm("read Gr: ", length(parts), " elements")
    Gr = [BB.parse_poly(p) for p in parts]
    logm("parsed; terms per element max ", maximum(length, Gr), ", total ", sum(length, Gr))
    S, G, LM = BB.build(Gr; log = logm)
    serialize("struct.jls", (S, G, LM))
    logm("struct.jls written")
else
    S, G, LM = deserialize("struct.jls")
    n = length(S.O)
    logm("loaded structure, |O| = ", n)
    e1 = BB.unitqv(n, S.idx[(0, 0, 0)])
    if mode == "commute"
        ok = true
        for (i, j) in ((1, 2), (1, 3), (2, 3))
            t = time(); bad = 0
            for s in 1:n
                u = BB.unitqv(n, s)
                a = BB.apply(S.ops[i], BB.apply(S.ops[j], u))
                b = BB.apply(S.ops[j], BB.apply(S.ops[i], u))
                (a.den == b.den && a.num == b.num) || (bad += 1)
            end
            logm("M_", "Ycb"[i], " M_", "Ycb"[j], " = M_", "Ycb"[j], " M_", "Ycb"[i], ": ",
                 bad == 0, " (", bad, " columns differ), seconds ", round(time() - t, digits = 1))
            ok &= bad == 0
        end
        logm("RESULT commute: ", ok)
    elseif mode == "gens"
        P = readpolys("b1_polys.txt")
        R1 = BB.parse_poly(read("R1_Q.txt", String))
        allok = true
        for (name, f) in (("E", P["Es"]), ("D", P["Ds"]), ("W", P["W"]), ("R1", R1))
            t = time()
            v = BB.apply_poly(S, f, e1)
            logm("phi(", name, ") = 0: ", BB.iszeroqv(v), "  (", length(f), " terms, seconds ",
                 round(time() - t, digits = 1), ")")
            allok &= BB.iszeroqv(v)
        end
        t = time(); nz = 0
        for (i, g) in enumerate(G)
            v = BB.apply_poly(S, g, e1)
            BB.iszeroqv(v) || (nz += 1; logm("  Gr element ", i, " NOT mapped to 0"))
        end
        logm("phi(Gr_i) = 0 for all ", length(G), " elements: ", nz == 0, " (seconds ", round(time() - t, digits = 1), ")")
        allok &= nz == 0
        # negative control: a polynomial not in the ideal (W + 1)
        Wp = copy(P["W"]); Wp[(0, 0, 0)] = get(Wp, (0, 0, 0), 0 // 1) + 1
        v = BB.apply_poly(S, Wp, e1)
        logm("control phi(W + 1) != 0: ", !BB.iszeroqv(v), " (", stat(v), ")")
        logm("RESULT gens: ", allok)
    elseif mode == "cert" || mode == "pert"
        order = mode == "cert" ? ARGS[2] : "me"
        R = parse(Int, mode == "cert" ? ARGS[3] : ARGS[2]); N = parse(Int, mode == "cert" ? ARGS[4] : ARGS[3])
        e = load_e()
        if mode == "pert"
            e = copy(e); e[1] += 1
            logm("NEGATIVE CONTROL: e replaced by e + 1")
        end
        lcD = load_m()
        v = e1
        steps = order == "me" ? vcat(fill(:m, N), fill(:e, R)) : vcat(fill(:e, R), fill(:m, N))
        cnt = Dict(:m => 0, :e => 0)
        for st in steps
            t = time()
            v = st == :m ? times_m(S, lcD, v) : BB.apply_univ_b(S, e, v; log = logm)
            cnt[st] += 1
            logm("after e^", cnt[:e], " m^", cnt[:m], ": seconds ", round(time() - t, digits = 1), ", ", stat(v))
            serialize(@sprintf("vec_%s_e%d_m%d.jls", mode == "pert" ? "pert" : order, cnt[:e], cnt[:m]), v)
        end
        logm("RESULT phi(", mode == "pert" ? "(e+1)" : "e", "^", R, " m^", N, ") = 0: ", BB.iszeroqv(v))
    elseif mode == "s0lm"
        # leading monomials of all S0 elements (dp, computed from all terms), minimal generators,
        # colength of the monomial ideal they generate, comparison with LM(Gr)
        txt = read("b1_Ip_dehom.txt", String)
        parts = split(strip(txt), ',')
        logm("S0: ", length(parts), " elements")
        L = BB.Mono[]
        for p in parts
            # parse exponents only (coefficients are not needed for leading monomials)
            q = replace(p, " " => "")
            best = (0, 0, 0); bk = (-1, 0, 0, 0)
            for t in eachmatch(r"[+-]?[^+-]+", q)
                ev = [0, 0, 0]
                for f in split(lstrip(t.match, ['+', '-']), '*')
                    isdigit(f[1]) && continue
                    ev[BB.VARIDX[f[1]]] += length(f) == 1 ? 1 : parse(Int, f[3:end])
                end
                m = (ev[1], ev[2], ev[3])
                if BB.dpkey(m) > bk; bk = BB.dpkey(m); best = m; end
            end
            push!(L, best)
        end
        mins = unique([l for l in L if !any(k -> k != l && BB.divides(k, l), L)])
        P = [minimum((l[i] for l in mins if sum(l) == l[i]); init = typemax(Int)) for i in 1:3]
        col = count(m -> !any(l -> BB.divides(l, m), mins), ((a, b, c) for a in 0:P[1]-1, b in 0:P[2]-1, c in 0:P[3]-1))
        logm("S0 leading monomials: ", length(unique(L)), " distinct, ", length(mins), " minimal generators; pure powers ", P,
             "; colength of <LM(S0)> = ", col)
        logm("minimal generators of <LM(S0)> = LM(Gr): ", Set(mins) == Set(LM))
    elseif mode == "s0"
        txt = read("b1_Ip_dehom.txt", String)
        parts = split(strip(txt), ',')
        logm("S0: ", length(parts), " elements")
        idxs = length(ARGS) == 3 && ARGS[2] == "range" ? (parse(Int, split(ARGS[3], ':')[1]):parse(Int, split(ARGS[3], ':')[2])) : [parse(Int, a) for a in ARGS[2:end]]
        nz = 0
        for i in idxs
            f = BB.parse_poly(parts[i])
            t = time()
            v = BB.apply_poly(S, f, e1)
            logm("phi(S0[", i, "]) = 0: ", BB.iszeroqv(v), " (", length(f), " terms, leading monomial ",
                 BB.leadmono(f), ", seconds ", round(time() - t, digits = 1), ")")
            BB.iszeroqv(v) || (nz += 1)
        end
        logm("RESULT s0: ", length(idxs), " elements checked, ", nz, " not mapped to 0")
    else
        error("unknown mode")
    end
end
end

main()
