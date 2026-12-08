# Joint system (20,40): w (40) = z (27, full20.jl) | q (13) = g (6), k13, x13, k14, x14, k16, k17, k18 of the left end (leftV.jl, k15 = 0); rank 18+12 = 30 by count
@isdefined(f20) || include("full20.jl"); @isdefined(resV) || include("leftV.jl")
hof(x, q) = [q[1:10];x;zero(q[1]);q[11:13]]
const RJ20 = 30; const ORDR20 = [99,2,3,4,5,5,6,6,7,7,8,8,8,9,9,9,9,10,10,10,10,10]
"de: difference x(left) - x(live) during a continuation"
fj20(w, de) = [f20(w[1:27]);resV(hof(w[1:4]+de,w[28:40]))]
scaleq(h, f) = [h[1:10].*f;h[16:18].*f]
"right stages 1'..17' and the middle stages l_1..l_5 (variable s): functionals, nodes, diagonal entries"
function right20(z::AbstractVector{S}) where S
    L = lin20(z); X = L.R; u = z[1:7]; w = z[9:end]; o = zero(S); e1,q1 = eig2(X.R.M2,1); e2,q2 = eig2(X.R.M2,-1); a = abc(u); h = L.D.P[4]; p1 = Tv(h)-z[8]*fit(h,9); l = [p1,h,L.D.P[3],L.D.P[2],L.D.P[1]]
    (nu=[X.nu;[X.R.P*q1];[X.R.P*q2];[X.n13];X.N9;[sg(10).*fit(unit(f),10) for f in l]], x=S[X.x;e1;e2;w[12];w[13];w[14];w[16];w[18];1-L.X.y1;1-z[8];(1 .- u[5:7])], k=S[X.k;o;o;w[11];o;o;w[15];w[17];L.X.a11;L.X.a22;o;a[1];a[3]], ord=ORDR20, L=L)
end
function nodes20(w); R = right20(w[1:27]); d,nl = nodesV(hof(w[1:4],w[28:40])); (d, nl, 1 .-R.x); end
