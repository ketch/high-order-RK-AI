# Joint system (21,43): w (45) = q (29, pat43.jl) | l (16) = g (6), k13, x13, x14, x15, k16, x16, k17, k19, k20, k21 of the left end (left43.jl, k18 = 0)
@isdefined(f43) || include("pat43.jl"); @isdefined(res43) || include("left43.jl")
const RJ43 = 38                # 21+17: one equation of the left end is dependent, because s_j = F(x_j)/F(x_1) with the same p
"monic cubic with the roots y: coefficients of 1, t, t^2"
cub3(y) = [-y[1]*y[2]*y[3],y[1]*y[2]+y[1]*y[3]+y[2]*y[3],-(y[1]+y[2]+y[3])]
"d (8) = x (5) | q0,q1,q2 -> s (4)"
function sofd(d::AbstractVector{S}) where S; F = Jv(tophi(mulp(polyN(d[1:5]),S[d[6:8];one(S)]))); a = dot(evp(d[1],10),F); [dot(evp(d[j],10),F)/a for j in 2:5]; end
hof43(d, l) = (s = sofd(d); o = zero(s[1]); [l[1:12];d[1];l[13];d[2];s[1];o;d[3];s[2];l[14];d[4];s[3];l[15];d[5];s[4];l[16]])
dof(q) = [q[1:5];cub3(q[6:8])]
"de (8): difference (left - live) of (x,q) during a continuation"
fj43(w, de) = [f43(w[1:29]);res43(hof43(dof(w[1:29])+de,w[30:45]))]
FJ43(w) = fj43(w,zeros(8))
"h (26), k18 = 0, scaled by f -> l, d"
lofh43(h, f) = [h[1:12]*f;h[14]*f;h[20]*f;h[23]*f;h[26]*f]
dofh43(h, f) = (q = q43(h); [h[IX]*f;q[1]*f^3;q[2]*f^2;q[3]*f])
leftn43(w) = nodes43(hof43(dof(w[1:29]),w[30:45]))
