# joint48.jl : order 22 with 48 stages, complete system (no tree equations, NOTES.md, Section 7).  z (53) = h' (24: leftX.jl without a_1 = 0) | w (16) | levels (13)
@isdefined(G44) || include("lev44.jl"); @isdefined(resX5) || include("leftX.jl")
const RK48 = 38
h25(q) = [q[1:20];zero(q[1]);q[21:24]]
qo48(z) = [z[16:20];z[25:53]]
F48(z; exl=5) = [resX5(h25(z[1:24]));G44x(qo48(z),5,exl;nx=5)]
const ORDR48 = [99;2;3;4;5;5;6;6;7;7;8;8;8;9;9;9;fill(10,5);fill(11,5)]
"1'..16', l_1..l_5 (order 10), middle stages with nodes y_5..y_1 (order 11): functionals, nodes (variable s), diagonal entries"
function right48(z::AbstractVector{S}; k34=(S(.1),S(.15))) where S
    q = qo48(z); D = G44(q,5;full=true,nx=5); w = q[6:21]; o = zero(S); R = right17([w;o;o;o];up=16,k3=k34[1],k4=k34[2]); e1,q1 = eig2(R.R.M2,1); e2,q2 = eig2(R.R.M2,-1); g = polyN(D.x); p = Vector{S}[]; for k in 1:5; v = tophi(g); push!(p,unit([v;zeros(S,max(0,11-length(v)))][1:11])); g = mulp(g,[-D.y[k],one(S)]); end
    (nu=[R.nu;[R.R.P*q1];[R.R.P*q2];[R.n13];R.N9;D.M;[sg(11).*p[k] for k in 5:-1:1]], x=S[R.x;e1;e2;w[12];w[13];w[14];w[16];[c[1] for c in D.c];[1-D.y[k] for k in 5:-1:1]], k=S[R.k;o;o;w[11];o;o;w[15];[c[2] for c in D.c];[diagk(D,k) for k in 5:-1:1]], ord=ORDR48, D=D)
end
