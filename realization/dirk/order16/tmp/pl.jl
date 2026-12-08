# planted test: U(6) of real ends -> (g, nu), recovery of an end from U(6); shape of real ends
include("../full7.jl"); using Random, Printf
rng = MersenneTwister(1); G = [v[7:16] for v in [parse.(Float64,split(l)) for l in eachline("start14.txt")]]; Mo = tab(Float64)[5]
"g, nu from U(6): relation Jp + t r + al p - nu r = 0"
function gnu(U); A = [JJ(U) TT(U) [U; zeros(1,2)]]; N = svd(A;full=true).V[:,6]; p = U*N[1:2]; r = U*N[3:4]; s = -U*N[5:6]; c = lsqv([p r], s); F = Mo[1:7,1:7]*Jv(p); F[2:7]/F[7], c[2], svdvals(A)[5:6]; end
P = Vector{Float64}[]; while length(P)<40; for q in sample_gen(rng;G=G,ns=.2); push!(P,q[1:10]); break; end; end
rt(g) = (n=5; C = zeros(5,5); for i in 1:4; C[i+1,i]=1; end; C[:,5] = -g[1:5]; eigvals(C))
h(p,C) = (R = genE3(p); U = ker(R[2][7:10],6); [R[1]; vec(C'*U)])
for (k,q) in enumerate(P[1:40])
    R = genE3(q); U = ker(R[2][7:10],6); g,nu,sv = gnu(U); U2 = U6of(g,nu); C = compl(U2); ok = 0; tr = 0
    if k<=8; for _ in 1:40; tr += 1; u() = -.1+1.2rand(rng); n(s) = s*randn(rng); p = rand(rng)<.5 ? rand(rng,G)+.15*randn(rng,10) : [rand(rng);n(2);n(.3);u();u();n(.3);u();u();n(.3);u()]; r = lm(p->h(p,C),p;maxit=100); ok += r[2]<1e-8; end; end
    @printf("%d: relation %.0e form %.0e  nu %.3f roots %s recovered %d/%d\n", k, sv[2]/sv[1], norm(C'*U), nu, string(round.(rt(g),digits=2)), ok, tr)
end
for l in eachline("logs/zeros_t7.txt"); q = parse.(Float64,split(l)); println("t7 zero: nu' ",round(q[10],digits=3)," roots ",round.(rt(q[5:9]),digits=2)); end
