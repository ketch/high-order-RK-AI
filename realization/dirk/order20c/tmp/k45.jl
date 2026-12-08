# k45.jl SEED SECONDS OUT LEFT POOL.. : 45 stages, middle block (rows21.jl) for fixed real left and right ends by Levenberg-Marquardt and continuation; output h (18) | z (60)
include("../rows21.jl"); include("../leftV.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1); P = reduce(vcat,[[parse.(Float64,split(l)) for l in eachline(f)] for f in ARGS[5:end]]); LE = [parse.(Float64,split(l)) for l in eachline(ARGS[4])]
ra() = -.1+1.2rand(rng); kk() = .3randn(rng); nod(z) = [0;1;z[38:46];(1 .-z[[20,22,24,28,33]]);(1 .-z[[12,13,14,16,18]])]
function main()
    t0 = time(); io = open(ARGS[3],"a"); c = zeros(Int,5); fin = Float64[]; tl = time(); it = Int[]; s0 = Float64[]
    while time()-t0<tmax
        if time()-tl>20; tl = time(); println("t ",round(time()-t0)," starts, zeros LM, zeros continuation, separated, regular ",c," best ",round.(first(sort(fin),5),sigdigits=2)," median ",isempty(fin) ? 0 : sort(fin)[end÷2+1]," s ",round.(first(sort(s0,rev=true),4),digits=2)); flush(stdout); end
        h = rand(rng,LE); h = h*((.6+.8rand(rng))/maximum(abs,h[11:14])); X = h[11:14]; b = nothing                    # best of 200 random pairs
        for _ in 1:20; w = start(P,rng); w===nothing && continue; R = right17(w); for _ in 1:10; q = [ra();kk();ra();kk();ra();randn(rng,2);kk();ra();randn(rng,3);kk();ra();randn(rng,4);[ra() for _ in 1:5];randn(rng,14)]; n = norm(joinR(rowsL([X;q[19:23]],q[24:37])[1],midr(R,q[1:18]))); (isfinite(n) && (b===nothing || n<b[1])) && (b = (n,w,q)); end; end
        b===nothing && continue; w = b[2]; q0 = b[3]; R = right17(w); f(q) = joinR(rowsL([X;q[19:23]],q[24:37])[1],midr(R,q[1:18])); c[1] += 1; c[1]==1 && println("numbers ",length(f(q0))," start ",b[1]," sv ",svdvals(ForwardDiff.jacobian(f,q0))[end])
        q = nothing; r = c[1]==1 ? lm(f,q0;maxit=300,tol=1e-12,stepmax=.5) : trycatch(()->lm(f,q0;maxit=300,tol=1e-12,stepmax=.5)); r!==nothing && (push!(fin,r[2]); if r[2]<1e-10 && maximum(abs,r[1])<30; c[2] += 1; q = r[1]; end)
        if q===nothing; v0 = f(q0); r = trycatch(()->cont((x,s)->f(x)-(1-s)*v0,q0,25;big=30.)); r!==nothing && (push!(s0,r[2]); r[2]==1 && (c[3] += 1; q = r[1])); end; q===nothing && continue
        z = [w;q[1:18];X;q[19:37]]; s = sep(nod(z)); sv = svdvals(ForwardDiff.jacobian(f,q)); s>1e-4 && (c[4] += 1; println(io,join([h;z]," ")); flush(io)); g = s>1e-4 && sv[25]>1e-8; g && (c[5] += 1)
        if c[2]+c[3]<=15; Q = live21(right45(z)); bb = [Q.b1;Q.eta]; @printf("%s res %.0e sep %.0e sv %.0e moments %.0e rows %.0e |b| %.0e..%.0e negative %d left %.0e\n  nodes %s\n  k %s G %s\n",g ? "GOOD" : "zero",norm(f(q)),s,sv[25],maximum(abs,consist21(Q)),Q.err,minimum(abs,bb),maximum(abs,bb),sum(bb.<0),norm(resV(h)),string(round.(nod(z),digits=3)),string(round.(Q.Z.k[18:27],digits=3)),string(round.(raw10(Q),sigdigits=2))); flush(stdout); end
    end
    println("end ",c)
end
main()
