# joint45.jl : order 21 with 45 stages, complete system without the tree equations.  z (53) = h' (17, left end without k15 = 0) | w (19) | y (5) | a (10) | k3', k4'
@isdefined(rowsA) || include("op21.jl"); @isdefined(resV) || include("leftV.jl")
const RK45 = 26
h18(q) = [q[1:14];zero(q[1]);q[15:17]]
"14 (rank 12) + 4 + 11 (rank 10) numbers; o: order of the right nodes, ex: explicit right middle stage"
function F45(z, o, ex); h = h18(z[1:17]); w = z[18:36]; R = right17(w); L = rowsA(h[11:14],z[37:41],z[42:51]); p = pairR(L.N,dataX(XV(R))); M = eigb(p.A,p.T); M===nothing && throw(DomainError(0,"complex nodes")); [resV(h);R.E;resO(M,o,ex)]; end
live45(z, o) = live21(rightO(z[18:36],z[11:14],z[37:41],z[42:51],o;k34=(z[52],z[53])))
g45t(z, o) = raw10(live45(z,o))
"line of o45.jl -> z, o, ex"
from45(v) = ([v[1:14];v[16:18];v[19:52];eltype(v)(.1);eltype(v)(.15)], Int.(v[53:57]), Int(v[58]))
