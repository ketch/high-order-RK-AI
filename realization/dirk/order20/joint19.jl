# Joint system (19,36): w (34) = z (21, full19.jl) | q (13) = g (6), k13, x13, k14, x14, k16, k17, k18 of the left end (leftV.jl, k15 = 0); rank 28
@isdefined(f19) || include("full19.jl"); @isdefined(resV) || include("leftV.jl")
hof(x, q) = [q[1:10];x;zero(q[1]);q[11:13]]
const RJ19 = 28
"de: difference x(left) - x(live) during a continuation"
fj19(w, de) = [f19(w[1:21]);resV(hof(w[1:4]+de,w[22:34]))]
scaleq(h, f) = [h[1:10].*f;h[16:18].*f]
leftnodes19(w) = nodesV(hof(w[1:4],w[22:34]))
function nodes19(w); R = right19(w[1:21]); d,nl = leftnodes19(w); (d, nl, 1 .-R.x); end
