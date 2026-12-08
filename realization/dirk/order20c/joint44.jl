# joint44.jl : order 21 with 44 stages, complete system without the tree equations.  z (48) = h' (17, left end without k15 = 0) | w (16) | levels (13, as q[21:33] of lev44.jl) | k3', k4'
const RK44 = 33
@isdefined(G44) || include("lev44.jl"); @isdefined(resV) || include("leftV.jl"); @isdefined(h18) || (h18(q) = [q[1:14];zero(q[1]);q[15:17]])
qof(z) = [z[11:14];z[18:46]]
"14 (rank 12) + 21 numbers, and the diagonal entry of the left middle stage exl if exl > 0"
function F44(z; exl=0); r = [resV(h18(z[1:17]));G44(qof(z),5)]; exl==0 ? r : [r;diagk(G44(qof(z),5;full=true),exl)]; end
function live44(z::AbstractVector{S}) where S
    q = qof(z); D = G44(q,5;full=true); w = q[5:20]; o = zero(S); R = right17([w;o;o;o];up=16,k3=z[47],k4=z[48]); Z = right21(R,w[[12,13,14,16]],S[w[11],o,o,w[15]],D.M,[c[1] for c in D.c],[c[2] for c in D.c],[D.x;D.y]); live21(Z)
end
