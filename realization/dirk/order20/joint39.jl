# Joint system (20,39): w (39) = q (28, full39.jl) | l (11) = g (6), k13, x13, k14, k16, k17 of the left end (leftW.jl, k15 = 0); rank 21+13 = 34 by count.  Tree equations: raw39 (4)
@isdefined(f39) || include("full39.jl"); @isdefined(resW) || include("leftW.jl")
const RJ39 = 34
"left data of the live system: x (4), s_j = F(x_j)/F(x_1) (3)"
xs(q) = (W = wordsY(q[1:7]); e(x) = dot(evp(x,9),W.F); a = e(q[1]); [q[1:4];e(q[2])/a;e(q[3])/a;e(q[4])/a])
hof39(d, l) = [l[1:8];d[1];l[9];d[2];d[5];zero(d[1]);d[3];d[6];l[10];d[4];d[7];l[11]]
"de (7): difference (left - live) of (x,s) during a continuation"
fj39(w, de) = [f39(w[1:28]);resW(hof39(xs(w[1:28])+de,w[29:39]))]
FJ39(w) = fj39(w,zeros(7))
raw39(w) = (q = w[1:28]; raw4(q;Q=live39(q)))
"h (19) with k15 = 0, scaled by f -> l"
lofh(h, f) = [h[1:8].*f;h[10]*f;h[16]*f;h[19]*f]
leftn39(w) = nodesW(hof39(xs(w[1:28]),w[29:39]))
