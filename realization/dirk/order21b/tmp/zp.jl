# zp.jl SEED NUMBER LIVE : tests of the tree sum (tree43) at live zeros with a real right end, z | w (27): double precision against 300 bits, and a planted value: S(k) = S(k*) is solved on random segments with a change of sign of S-S(k*)
include("../joint43.jl"); using Random, Printf; const B = BigFloat
rng = MersenneTwister(parse(Int,ARGS[1])); Z = [parse.(Float64,split(l)) for l in eachline(ARGS[3])]; setprecision(B,300)
function hp(q); for it in 1:12; r = f43(q); norm(r)<1e-60 && return q; J = ForwardDiff.jacobian(f43,q); F = svd(Float64.(J)); U = B.(F.U[:,1:RK43]); V = B.(F.V[:,1:RK43]); q -= V*lsqv(U'*J*V,U'*r); end; println("  high precision: residual ",Float64(norm(f43(q)))); q; end
for c in 1:parse(Int,ARGS[2])
    z = rand(rng,Z)[1:27]; k = .01 .+.6rand(rng,2); q = [z;k]; a = tree43(live43(q)); Q = live43(hp(B.(q))); mo,bt = consist43(Q); b = tree43(Q); S(k) = tree43(live43([z;k])); s0 = S(k); K = [(.01 .+.8rand(rng,2)).*rand(rng,[-1,1],2) for _ in 1:40]; V = [S(x)-s0 for x in K]; p = findall(>(0),V); m = findall(<(0),V)
    @printf("zero: tree double %.6e, 300 bits %.6e, moments %.1e %.1e, change of sign %d %d\n",a,Float64(b),Float64(maximum(abs,mo)),Float64(maximum(abs,bt)),length(p),length(m)); (isempty(p) || isempty(m)) && continue
    for _ in 1:3; x = K[rand(rng,p)]; y = K[rand(rng,m)]; for _ in 1:55; h = (x+y)/2; S(h)-s0>0 ? (x = h) : (y = h); end; @printf("   planted %.8e found %.8e at %s (planted at %s)\n",s0,S(x),string(round.(x,digits=4)),string(round.(k,digits=4))); end; flush(stdout)
end
