# zz.jl SEED SECONDS OUT SOLFILE [LINE]: real stages 2..8 at the left with h1(m^2) = h2(m^2) = 0.  output: z (19) p (9) k3 k4
include("../zrec.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); io = open(ARGS[3],"a"); t0 = time(); S0 = [parse.(Float64,split(l)) for l in eachline(ARGS[4])]; n = 0; nr = 0
length(ARGS)>4 && (S0 = S0[[parse(Int,ARGS[5])]])
while time()-t0<tmax
    z = rand(rng,S0); c = z[1:5]; D = zdata(c); Q = live(z)
    for p in recz(rng,c;tries=20)
        global nr += 1; f(q) = [zres(q[1:9],D); msq2(q[1:9],q[10:11])[1]]
        for _ in 1:6
            q = [p;.3*randn(rng,2)]; q,r,it = lm(f,q;maxit=150,stepmax=.2); (r<1e-10 && maximum(abs,q)<10) || continue; H = lefthalf(q[1:9],q[10:11],c); R,A,err = tableau(H.nu,ORDL,H.x,H.k,13); s = sep([H.x;0;Q.y][[2:13;14:end]]); s<1e-3 && continue; global n += 1
            sv = svdvals(ForwardDiff.jacobian(f,q)); @printf("LEFT %d r %.0e sep %.1e max|A1| %.1e err %.0e Znodes %s diag %s sv %.1e\n",n,r,s,maximum(abs,A),err,string(round.(H.x[2:8],digits=3)),string(round.(H.k,digits=3)),sv[8]); println(io,join([z;q]," ")); flush(io); flush(stdout)
        end
    end
end
println("recovered ",nr," with m^2 ",n)
