# Live system (19,36): z (21) = u (9: x1..x4, y1..y5) | xi,th,k3,k4,k6,x6,x7,k8,x8,x9,k10,x10 (ten stages of the right end, variable s); pattern: l_1 and l_3 explicit
@isdefined(g19) || include("e19.jl"); @isdefined(planesP) || include("ends.jl")
const NZ19 = 21; const RK19 = 16
function lin19(z::AbstractVector{S}) where S
    u = z[1:9]; N3 = N3of(u[1:4],u[5:9]); r,k,w = midres(u[1:4],u[5:9],N3.M,8); nu,x,kk,E = first8(z[10:18]); gen910!(nu,x,kk,E,z[19],z[20],z[21]); R = right12U(ker(nu[7:10],6)); H = compl(N3.M); (res=[N3.e;r[6:end];k[3];E;vec(H'*(sg(8).*R.P))], N3=N3, k=k, nu=nu, x=x, kk=kk, R=R)
end
f19(z) = lin19(z).res
"right stages 1'..18' (variable s)"
const ORDR19 = [99,2,3,4,5,5,6,6,7,7,8,8,8,9,9,9,9,9]
function right19(z::AbstractVector{S}) where S
    X = lin19(z); M = X.N3.M; e1,q1 = eig2(X.R.M2,1); e2,q2 = eig2(X.R.M2,-1); n11 = X.R.P*q1; n12 = X.R.P*q2; P = sg(8).*X.R.P; Mo = orth(M); g = unit(Mo*compl(Mo'*P)[:,1]); o = zero(S)
    P7 = P[1:7,:]; R4 = orth([P7 Jmat(S)[1:7,1:8]*P]); g7 = g[1:7]-R4*(R4'*g[1:7]); kg = dot(g7,Jmat(S)[1:7,1:8]*g)/dot(g7,g7); yg = dot(g7,Tmat(S)[1:7,1:8]*g)/dot(g7,g7); Ch = chainp(z[1:4],z[5:9],9)
    (nu=[X.nu;[n11];[n12];[sg(8).*g];[sg(9).*pad(unit(Ch[i+1]),9) for i in 1:5]], x=[X.x;e1;e2;1-yg;(1 .- z[5:9])], k=[X.kk;o;o;kg;X.k], ord=ORDR19, X=X)
end
