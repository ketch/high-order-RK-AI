# qg.jl IN LINE : dimension of the span of the weights b at the stages 5'..26' when only k3', k4' vary, and at 11'..26' when k3', k4' and the hidden parameter of 1'..10' vary
using Random, Printf; rng = MersenneTwister(1); include("../dbl22.jl")
z = load64([ARGS[1]])[parse(Int,ARGS[2])]; setz!(z); G = pinvF(Fz,z,RZ); x = projD(Fz,DD.(z),RZ,G)[1]; Q0 = lv(x)
W = [lv(rk34!(copy(x))) for _ in 1:30]; D = reduce(hcat,[f64(q.eta[5:26]./Q0.eta[5:26]) for q in W]); println("k3', k4': singular values, 5'..26' ",round.(svdvals(D./[norm(D[:,j]) for j in 1:30]'),sigdigits=2))
# hidden direction: only z[32:41] (1'..10') varies, 13' and everything before fixed
J = ForwardDiff.jacobian(Fz,z); J2 = J[:,32:41]; S = svd(J2); println("singular values of the derivative with respect to 1'..10' ",round.(S.S,sigdigits=2)); h(y) = Fz([y[1:31];y[32:41];y[42:45]]); y = copy(x); V = []
for st in 1:12; global y; J2 = ForwardDiff.jacobian(e->Fz([f64(y[1:31]);e;f64(y[42:45])]),f64(y[32:41])); S = svd(J2;full=true); d = S.V[:,10]; st>1 && dot(d,dold)<0 && (d = -d); global dold = d; e = y[32:41]+DD.(.04d); for _ in 1:6; r = f64(Fz([y[1:31];e;y[42:45]])); c = S.V[:,1:9]*((S.U[:,1:9]'*r)./S.S[1:9]); e -= DD.(c); norm(c)<1e-24 && break; end; y = [y[1:31];e;y[42:45]]; println("  residual ",norm(f64(Fz(y)))); for _ in 1:4; push!(V,lv(rk34!(copy(y)))); end; end
D = reduce(hcat,[f64(q.eta[11:26]./Q0.eta[11:26]) for q in V]); println("with the hidden parameter: 11'..26' ",round.(svdvals(D./[norm(D[:,j]) for j in axes(D,2)]'),sigdigits=2)); println("  change of t, x at 11'..26' ",maximum(abs,f64((V[end].tr./V[end].eta./Q0.tr.*Q0.eta)[11:26].-1)))
D = reduce(hcat,[f64([q.b1;0*q.eta])[1:6] for q in V]); println("b at the left live stages, singular values ",round.(svdvals(D),sigdigits=2))
