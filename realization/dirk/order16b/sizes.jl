# sizes.jl SEED SECONDS OUT SOLFILE: live solutions z -> real stages 2..8 with the equations for m^2 -> complete tableau (300 bits), sizes.  Output: z, p, k3, k4 if max|a| is below the limit
include("assemble.jl"); using Random
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); io = open(ARGS[3],"a"); t0 = time(); setprecision(B,300)
S0 = [parse.(Float64,split(l)) for l in eachline(ARGS[4])]; best = Inf; nb = 0
while time()-t0<tmax
    z0 = rand(rng,S0); Q0 = live(z0); minimum(abs,Q0.eta)<1e-5 && continue; z = z0; c = z[1:5]; D = zdata(c)
    for p in recz(rng,c;tries=12), _ in 1:3
        f(q) = [zres(q[1:9],D); msq2(q[1:9],q[10:11])[1]]; q,r,it = lm(f,[p;.3*randn(rng,2)];maxit=120,stepmax=.2); (r<1e-10 && maximum(abs,q)<4) || continue
        H = lefthalf(q[1:9],q[10:11],c); s = sep([H.x;Q0.y]); s<1e-3 && continue
        A,b,cc,info = assemble(B.(z),B.(q)); global nb += 1; m = Float64(maximum(abs,A)); if m<max(1.3best,60); println(nb," line ",findfirst(==(z0),S0)," ",info); println(io,join([z;q]," ")); flush(io); flush(stdout); end; global best = min(best,m)
    end
end
println("tableaux ",nb," best ",best)
