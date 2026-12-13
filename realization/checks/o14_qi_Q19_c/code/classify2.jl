# Exact classification of all roots removed by the guard divisions.
# julia --project=env classify2.jl regular_polys.txt boundary-bases.json IDX...
# G := product of the removed factors (C(alpha,x) = G * W).  G is split exactly, by verified gcds over K0, into
#   x     : x = 0                                    (chart guard)
#   q=0   : all coefficients of q vanish             (pencil reduces to h; the case f ~ h, handled separately)
#   cubic : d = gcd(d_i) = 0, the (3,3) curve        (all flag minors vanish; handled separately)
#   m=n=0 : flag pair vanishes off the cubic         (isolated pencil base; handled separately)
#   n=0   : n = 0, m != 0, d != 0                    (only pencil member solving the flag equations is q: f_5 = 0)
#   v1=0  : n != 0, v_1 = 0                          (f proportional to v, f_1 = 0)
#   rank  : n != 0, all seven cofactors of v vanish  (rank < 6)
# in this order (a root is assigned to the first class whose polynomials all vanish there).
include("ff.jl")
include("flagdata.jl")

function main()
    C, v = load_data(ARGS[1])
    bases = load_bases(ARGS[2])
    fd = flag_data(ARGS[1])
    minorsT = terms_of.(universal_minors())
    bx(P) = mpoly_to_byx(P)
    classes = [("x", :x), ("q=0", [bx(fd.qv[i]) for i in 2:5]), ("cubic", [bx(fd.d)]),
               ("m=n=0", [bx(fd.m), bx(fd.n)]), ("n=0", [bx(fd.n)]), ("v1=0", :v1), ("rank", :rank)]
    for a in ARGS[3:end]
        idx = parse(Int, a)
        L = bases[idx+1]
        (L == alpha || L == alpha - 1) && continue
        W = fibre(C, L); deg0 = xdeg(W)
        G = [one(QA)]
        for which in (:x, :v1, :v5, :rank)
            while true
                g = exact_gcd(W, which, v, L, minorsT, io = devnull)
                g === nothing && break
                Q, R = divrem_K0(W, g, L); @assert isz(R)
                W = trim(Q); G = trim(mul_K0(G, g, L))
            end
        end
        @assert trim(mul_K0(G, W, L)) == trim(fibre(C, L))
        counts = Pair{String,Int}[]
        for (name, which) in classes
            tot = 0
            while xdeg(G) > 0
                g = exact_gcd(G, which, v, L, minorsT, io = devnull)
                g === nothing && break
                Q, R = divrem_K0(G, g, L); @assert isz(R)
                G = trim(Q); tot += xdeg(g)
            end
            push!(counts, name => tot)
        end
        @assert xdeg(G) == 0 "unclassified removed roots"
        println("[X] base ", idx, " (degree ", degree(L), "): deg C(alpha,x) = ", deg0, ", surviving W = ", xdeg(W),
                ", removed roots by class (relative degree, with multiplicity): ", join(["$k $c" for (k, c) in counts if c > 0], ", "))
    end
end
main()
