# m45.jl SEED SECONDS OUT LEFT POOL.. : zeros of the middle block of 45 stages for fixed random real left ends (LEFT: output of b3.jl, bw.jl) and right ends; output h (18) | z (46)
include("../tab21.jl"); include("../leftV.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1); P = reduce(vcat,[[parse.(Float64,split(l)) for l in eachline(f)] for f in ARGS[5:end]]); LE = [parse.(Float64,split(l)) for l in eachline(ARGS[4])]
ra() = -.1+1.2rand(rng); kk() = .3randn(rng)
nod(z) = [0;1;z[38:46];(1 .-z[[20,22,24,28,33]]);(1 .-z[[12,13,14,16,18]])]
function main()
    t0 = time(); io = open(ARGS[3],"a"); c = zeros(Int,4); fin = Float64[]; tl = time()
    while time()-t0<tmax
        if time()-tl>20; tl = time(); println("t ",round(time()-t0)," starts, zeros, separated, regular ",c," best ",round.(first(sort(fin),5),sigdigits=2)," median ",isempty(fin) ? 0 : sort(fin)[end÷2+1]); flush(stdout); end
        w = start(P,rng); w===nothing && continue; au = [ra();kk();ra();kk();ra();randn(rng,2);kk();ra();randn(rng,3);kk();ra();randn(rng,4);[ra() for _ in 1:5]]; c[1] += 1; h = rand(rng,LE); h = h*((.6+.8rand(rng))/maximum(abs,h[11:14])); X = h[11:14]; f(q) = g45(w,[q[1:18];X;q[19:23]]); c[1]==1 && println("numbers ",length(f(au)))
        q = c[1]==1 ? lm(f,au;maxit=200,tol=1e-12,stepmax=.3) : trycatch(()->lm(f,au;maxit=200,tol=1e-12,stepmax=.3)); q===nothing && continue; push!(fin,q[2]); (q[2]<1e-10 && maximum(abs,q[1])<20) || continue; z = [w;q[1][1:18];X;q[1][19:23]]; c[2] += 1; s = sep(nod(z)); sv = svdvals(ForwardDiff.jacobian(f45,z)); s>1e-4 && (c[3] += 1; println(io,join([h;z]," ")); flush(io)); g = s>1e-4 && sv[19]>1e-8; g && (c[4] += 1)
        (c[2]<=12 || (g && c[4]<20)) && (Q = live21(right45(z)); println("moments ",maximum(abs,consist21(Q))," rows ",Q.err," |b| ",minimum(abs,[Q.b1;Q.eta])," ",maximum(abs,[Q.b1;Q.eta])," signs ",sum([Q.b1;Q.eta].<0)," G ",round.(raw10(Q),sigdigits=2)," left ",norm(resV(h))); @printf("%s it %d res %.0e sep %.0e sv %s\n  nodes %s k %s\n",g ? "GOOD" : "zero",q[3],q[2],s,string(round.(sv[17:19],sigdigits=1)),string(round.(nod(z),digits=3)),string(round.(diagL(z[38:46],W5of(midr(right17(z[1:19]),z[20:37]))),digits=3))); flush(stdout))
    end
    println("end ",c)
end
main()
