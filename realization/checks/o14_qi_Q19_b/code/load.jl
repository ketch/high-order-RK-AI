# Loader for the regular II-beta F2 curve C(k,x) (bidegree (48,29)) and the five shape coordinates
# v_1..v_5 (bidegree (14,8)), from regular_polys.txt written by the team's
# realization/checks/o14_branch2_b/jl/regular.jl (exact rebuild from the README definitions over Q).
using Nemo
const RQ, (kk, xx) = polynomial_ring(QQ, ["k", "x"])
function parse_terms(line)
    p = zero(RQ)
    for t in split(line, ";")
        ev, cf = split(t, ":")
        e1, e2 = parse.(Int, split(ev, ","))
        n, d = split(cf, "/")
        p += QQ(parse(BigInt, n), parse(BigInt, d)) * kk^e1 * xx^e2
    end
    p
end
function load_regular(path)
    L = readlines(path)
    C = parse_terms(L[1])
    v = [parse_terms(L[1+i]) for i in 1:5]
    C, v
end
