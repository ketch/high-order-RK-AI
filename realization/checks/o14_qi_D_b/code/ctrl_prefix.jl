# Controls for the eight-prefix test (br2.jl): genuine one-end shapes of the three compact charts (team specs
# o14_a2_endcharts_b2/specs/chart{1,2,3}.json: shape f(k,u) and curve C(k,u)) at random residue points, scaled to
# a random physical opening scale, must pass the prefix of their own state and flag when the pairing (which needs
# the true partner) is dropped. Random quintics must fail all eight.
#   julia ctrl_prefix.jl p
using Nemo, Random
include("br2.jl"); include("util.jl")
const STATEFLAG = Dict(1 => (:I, :beta, :F2), 2 => (:II, :alpha, :F2), 3 => (:II, :beta, :F4))
function main()
    p = parse(Int, ARGS[1]); K = GF(p); Random.seed!(1)
    Ku, _ = polynomial_ring(K, "u")
    for i in 1:3
        d = JSON.parsefile("specs/chart$i.json"); f = [QP(x) for x in d["f"]]; C = QP(d["C"])
        ntest = 0
        while ntest < 3
            k0 = K(rand(2:p-1))
            cs = [zero(K) for _ in 0:qdegs(C)[2]]
            for (a, b, n, dd) in C.t; cs[b+1] += qcoef(K, n, dd) * k0^a; end
            rts = [r for (L, r, e) in roots_closure(Ku(cs)) if L === K]
            isempty(rts) && continue
            u0 = rts[1]; fv = [qeval(x, k0, u0) for x in f]
            c = K(rand(2:p-1)); v = [c^(5 - j) * fv[j] for j in 1:5]
            fp = [K(rand(1:p-1)) for _ in 1:5]
            res = Dict()
            for (op, lev, fl) in EIGHT
                e1, P1, n1 = prefix_system(v, fp, op, lev, fl; pairing=false)
                e2, P2, n2 = prefix_system(v, fp, op, lev, fl; pairing=true)
                res[(op, lev, fl)] = (!projectively_empty(e1, P1, n1), !projectively_empty(e2, P2, n2))
            end
            own = STATEFLAG[i]
            println("chart $i point k=$k0 u=$u0 scale $c: own prefix $own nonempty without pairing: $(res[own][1]); ",
                    "nonempty (without / with pairing) for all eight: ", [(k, v) for (k, v) in res])
            @assert res[own][1]
            ntest += 1
        end
    end
    nfail = 0
    for trial in 1:5
        v = [K(rand(1:p-1)) for _ in 1:5]; fp = [K(rand(1:p-1)) for _ in 1:5]
        ok, pas = eight_prefixes(v, fp)
        println("random quintic $trial: all eight empty: $ok ", pas)
        ok || (nfail += 1)
    end
    println("controls done; random quintics not excluded: $nfail of 5")
end
main()
