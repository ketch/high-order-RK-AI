# Driver: julia --project=env run.jl regular_polys.txt boundary-bases.json IDX [IDX ...]
# For each base index (from 0, as in boundary-bases.json): exact guard/rank divisions over K0 and the
# place test at several degree-one places.  Environment: FF_NOREMOVE=x,v1,v5,rank skips those removals
# (negative controls); FF_IGNORE_OPENING=1 runs the test also at k = 0, 1 (control);
# FF_PLACES="idx@p:k0,..." adds given places (e.g. ChatGPT's) to the test list of base idx.
include("ff.jl")

function places_from(L, pstart, count)
    out = Tuple{Int,Int}[]
    p = pstart
    while length(out) < count
        p = Int(next_prime(ZZ(p)))   # smallest prime > p (Nemo): start 1008 gives 1009
        F = Nemo.Native.GF(p); Ft, t = polynomial_ring(F, "t")
        Lc = [redq(F, coeff(L, i)) for i in 0:degree(L)]
        any(isnothing, Lc) && continue
        Lb = Ft(Lc)
        degree(Lb) == degree(L) || continue
        for r in sort([Int(Nemo.data(z)) for z in roots(Lb)])
            iszero(derivative(Lb)(F(r))) && continue
            push!(out, (p, r))
            break
        end
    end
    out
end

function main()
    C, v = load_data(ARGS[1])
    bases = load_bases(ARGS[2])
    @assert length(bases) == 16
    t0 = time()
    minorsT = terms_of.(universal_minors())
    D6T = terms_of(universal_disc6())
    println("[setup] universal minors: ", [length(T) for T in minorsT], " terms; Disc_6: ", length(D6T), " terms; ",
            round(time() - t0, digits = 1), " s")
    skip = Set(Symbol.(filter(!isempty, split(get(ENV, "FF_NOREMOVE", ""), ","))))
    # FF_PLACES="idx@p:k0,..." : extra places for base idx (e.g. ChatGPT's places from its log)
    extra = Dict{Int,Vector{Tuple{Int,Int}}}()
    for s in filter(!isempty, split(get(ENV, "FF_PLACES", ""), ","))
        i, pk = split(s, "@"); pp, kk = parse.(Int, split(pk, ":"))
        push!(get!(extra, parse(Int, i), Tuple{Int,Int}[]), (pp, kk))
    end
    for a in ARGS[3:end]
        idx = parse(Int, a)
        L = bases[idx+1]
        println("\n[base] index ", idx, " degree ", degree(L), " L = ", string(L)[1:min(end, 70)])
        if (L == alpha || L == alpha - 1) && get(ENV, "FF_IGNORE_OPENING", "") != "1"
            println("[result] index ", idx, ": opening guard k(k-1) vanishes on the whole fibre: forbidden")
            continue
        end
        t1 = time()
        W = fibre(C, L)
        println("  deg_x C(alpha,x) = ", xdeg(W), " (", 29 - xdeg(W), " roots at x = oo)")
        removed = Any[]
        for which in (:x, :v1, :v5, :rank)
            which in skip && (println("  SKIPPING removal of ", which, " (control)"); continue)
            while true
                g = exact_gcd(W, which, v, L, minorsT)
                g === nothing && break
                Q, R = divrem_K0(W, g, L)
                @assert isz(R)
                @assert trim(mul_K0(g, Q, L)) == trim(W) "multiplying back failed"
                println("  [X] removed factor of degree ", length(g) - 1, " (", which, "), verified: g | W, g | ",
                        which == :rank ? "all seven cofactors" : string(which), ", g * (W/g) = W")
                W = trim(Q)
                push!(removed, g)
            end
        end
        println("  surviving shape polynomial W: degree ", xdeg(W), "; exact part ", round(time() - t1, digits = 1), " s")
        pl = unique(vcat(get(extra, idx, Tuple{Int,Int}[]), places_from(L, 1008, 2), places_from(L, 1_000_000, 1)))
        npass = 0
        for (p, k0) in pl
            r = place_test(W, removed, v, L, p, k0, minorsT, D6T)
            if hasproperty(r, :degW)
                println("  place (", p, ", ", k0, "): ", r.ok ? "PASS" : "FAIL", " [", r.why, "]; deg Wbar ", r.degW,
                        ", squarefree degree ", r.sqf, ", gcd with interpolated D: degree ", r.g_interp,
                        " (deg D(x) = ", r.Ddeg, "); distinct guarded rank-six residue roots ", r.ctl)
            else
                println("  place (", p, ", ", k0, "): not usable [", r.why, "]")
            end
            r.ok && (npass += 1)
        end
        println("[result] index ", idx, ": ", npass > 0 ? "EXCLUDED" : "NOT EXCLUDED", " (surviving degree ", xdeg(W),
                ", passing places ", npass, " of ", length(pl), "); ", round(time() - t1, digits = 1), " s")
    end
end
main()
