include("../full7.jl"); using Random, Printf
rng = MersenneTwister(2); Mo = tab(Float64)[5]
function gn(nu); U = ker(nu[1:4],6); S = eltype(U); A = [JJ(U) TT(U) [U; zeros(S,1,2)]]; w = [lsqv(A[:,1:5],-A[:,6]); one(S)]; e = norm(A*w); p = U*w[1:2]; r = U*w[3:4]; c = lsqv([p r],-U*w[5:6]); F = tab(basetype(S))[5][1:7,1:7]*Jv(p); [F[2:6]/F[7]; c[2]], e; end
k = 0
while k<8
    P = sample_t7(rng); isempty(P) && continue; q = P[1]; L = t7live(q); g,e = gn(L.nu); maximum(abs,g)<50 || continue; global k += 1
    x,y = q[1],q[6]; ee = -g[5]-2x-2y; J = ForwardDiff.jacobian(q->[t7live(q).E; gn(t7live(q).nu)[1]], q); Ne = nullspace(J[1:4,:]; atol=1e-9); sv = svdvals(J[5:end,:]*Ne)
    M = hc([evp(x,8),evp(y,8),evp(q[7],8)]); n = L.nu[5]; a = lsqv(M,n); fx = ForwardDiff.derivative(t->evalpoly(t,[g[1:5];1.]),x)
    @printf("x %.3f y %.3f e %.3f nu %.3f x11 %.3f x12 %.3f: F has the form %.0e, dim of ends %d, sv of the image %s, nu11 live %.0e\n", x,y,ee,g[6],q[7],q[8],norm(tg(x,y,ee)-[g[1:5];1.]),size(Ne,2),string(round.(sv,sigdigits=2)),norm(M*a-n))
end
