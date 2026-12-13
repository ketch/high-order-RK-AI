# Classification of the roots removed by the guard divisions (why their removal is allowed).
# julia --project=env classify.jl regular_polys.txt boundary-bases.json IDX...
#
# Rebuilds the flag pair (m, n) of the regular chart from h, q (lines 7-18 of regular_polys.txt) exactly
# as in o14_branch2_b/jl/regular.jl (pencil f = h + lambda q, flag minors A_i + lambda B_i = 0 with
# (A_i, B_i) = d_i (m, n)), checks fstar = n h - m q = cont * v, and for every removed factor g of
# C(alpha, x) reports which of n, m, cont, v_1..v_5, all A_i, B_i vanish on it.
include("ff.jl")

include("flagdata.jl")

# is P zero on all roots of g (P = 0 mod g, exact), or coprime to g (checked at a degree-one place)?
function status(P::Vector, g, L, place)
    Pr = trim(divrem_K0(fibre(P, L), g, L)[2])
    isz(Pr) && return "0"
    p, k0 = place
    F = Nemo.Native.GF(p); Fx, x = polynomial_ring(F, "x")
    red(c) = redQA(F, one(F), F(k0), c)
    gb = Fx([red(c) for c in g]); Pb = Fx([red(c) for c in Pr])
    @assert degree(gb) == length(g) - 1
    degree(gcd(gb, Pb)) == 0 ? "unit" : "mixed?"
end

function main()
    C, v = load_data(ARGS[1])
    bases = load_bases(ARGS[2])
    fd = flag_data(ARGS[1])
    minorsT = terms_of.(universal_minors())
    P = Dict("n" => mpoly_to_byx(fd.n), "m" => mpoly_to_byx(fd.m), "cont" => mpoly_to_byx(fd.cont),
             "cubic" => mpoly_to_byx(fd.d))
    for a in ARGS[3:end]
        idx = parse(Int, a)
        L = bases[idx+1]
        (L == alpha || L == alpha - 1) && continue
        # a degree-one place (first prime >= 1009 with a simple root)
        place = nothing; p = 1008
        while place === nothing
            p = Int(next_prime(ZZ(p)))
            F = Nemo.Native.GF(p); Ft, t = polynomial_ring(F, "t")
            Lb = Ft([F(numerator(coeff(L, i))) for i in 0:degree(L)])
            degree(Lb) == degree(L) || continue
            for z in roots(Lb)
                iszero(derivative(Lb)(z)) || (place = (p, Int(Nemo.data(z))); break)
            end
        end
        W = fibre(C, L)
        println("\n[base] index ", idx, " degree ", degree(L), "; place ", place)
        for which in (:x, :v1, :v5, :rank)
            while true
                g = exact_gcd(W, which, v, L, minorsT, io = devnull)
                g === nothing && break
                Q, Rm = divrem_K0(W, g, L); @assert isz(Rm)
                W = trim(Q)
                st = Dict(k => status(val, g, L, place) for (k, val) in P)
                vst = [status(v[i], g, L, place) for i in 1:5]
                fl = all(status(mpoly_to_byx(f), g, L, place) == "0" for f in vcat(fd.Am, fd.Bm))
                cls = which == :x ? "x = 0 (chart guard)" :
                      fl ? "all flag minors vanish: free pencil over the point (isolated pencil base or (3,3) curve)" :
                      st["n"] == "0" ? "n = 0, flag minors not all zero: no finite pencil point; f = q has f_5 = 0" :
                      st["n"] == "unit" ? "n != 0: shape proportional to v, guard $(which) vanishes" : "mixed"
                println("  removed degree ", length(g) - 1, " (", which, "): n ", st["n"], ", m ", st["m"], ", content ",
                        st["cont"], ", cubic d ", st["cubic"], ", v_1..v_5 ", vst, ", all flag minors zero: ", fl, "  => ", cls)
            end
        end
    end
end
main()
