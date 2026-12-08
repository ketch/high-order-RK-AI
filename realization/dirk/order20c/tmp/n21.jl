# n21.jl SEED SECONDS OUT EX POOL.. : zeros of f21 from random real right ends (pools); EX: position of the explicit stage among the five left middle stages (0: random)
include("../live21.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); ex0 = parse(Int,ARGS[4]); BLAS.set_num_threads(1); P = reduce(vcat,[[parse.(Float64,split(l)) for l in eachline(f)] for f in ARGS[5:end]])
function roots1(f, a, b, n); xs = range(a,b,length=n).+rand(rng)*(b-a)/n; v = f.(xs); o = Float64[]; for i in 1:n-1; (isfinite(v[i]) && isfinite(v[i+1]) && v[i]*v[i+1]<0) || continue; x0 = xs[i]; x1 = xs[i+1]; f0 = v[i]; for _ in 1:45; m = (x0+x1)/2; g = f(m); if g*f0>0; x0 = m; f0 = g; else x1 = m; end; end; x = (x0+x1)/2; abs(f(x))<1e-9 && push!(o,x); end; o; end
ra() = -.1+1.2rand(rng); kk() = .3randn(rng)
"real right end with l_1..l_5: r (25)"
function startr()
    w = start(P,rng); w===nothing && return nothing; w = w[1:16]; R = right17([w;zeros(3)];up=16); norm(R.E)<1e-9 || return nothing; b = zeros(9); e(i) = mid5(R,b;up=i)[2][i]
    for i in 1:2; r = filter(x->abs(x)>1e-3 && (i==1 || abs(x-b[1])>1e-3),roots1(x->(b[i] = x; e(i)),-1.,2.,60)); isempty(r) && return nothing; b[i] = rand(rng,r); end
    b[3] = kk(); r = roots1(x->(b[4] = x; e(3)),-.5,1.5,40); isempty(r) && return nothing; b[4] = rand(rng,r); b[5:9] = [kk(),ra(),kk(),ra(),pi*rand(rng)]; [w;b]
end
nod(z) = [0;1;z[26:34];(1 .-z[[17,18,20,22,24]]);(1 .-z[[12,13,14,16]])]
function main()
    t0 = time(); io = open(ARGS[3],"a"); c = zeros(Int,5); fin = Float64[]; tl = time()
    while time()-t0<tmax
        if time()-tl>20; tl = time(); println("t ",round(time()-t0)," tries, starts, zeros, separated, regular ",c," best ",round.(first(sort(fin),5),sigdigits=2)," median ",isempty(fin) ? 0 : sort(fin)[end÷2+1]); flush(stdout); end
        c[1] += 1; r = c[2]<1 ? startr() : trycatch(startr); r===nothing && continue; ex = ex0==0 ? rand(rng,1:5) : ex0; f(z) = f21(z;ex=ex)
        for _ in 1:3
            z = [r;[ra() for _ in 1:9]]; c[2] += 1; c[2]==1 && println("right residual ",norm(f(z)[1:7])," total ",norm(f(z))," numbers ",length(f(z)))
            q = c[2]==1 ? lm(f,z;maxit=150,tol=1e-12,stepmax=.3) : trycatch(()->lm(f,z;maxit=150,tol=1e-12,stepmax=.3)); q===nothing && continue; push!(fin,q[2]); (q[2]<1e-10 && maximum(abs,q[1])<20) || continue; z = q[1]; c[3] += 1; s = sep(nod(z)); s>1e-4 && (c[4] += 1); sv = svdvals(ForwardDiff.jacobian(f,z)); g = s>1e-4 && sv[22]>1e-8 && sv[23]<1e-3*sv[22]; g && (c[5] += 1)
            W5 = W5of(mid5(right17([z[1:16];zeros(3)];up=16),z[17:25])[1])
            (c[3]<=12 || g) && (@printf("%s ex %d it %d res %.0e sep %.0e sv %s\n  nodes %s k %s\n",g ? "GOOD" : "zero",ex,q[3],q[2],s,string(round.(sv[20:23],sigdigits=1)),string(round.(nod(z),digits=3)),string(round.(diagL(z[26:34],W5),digits=3))); flush(stdout)); s>1e-4 && (println(io,join(z," ")," ",ex); flush(io))
        end
    end
    println("end ",c)
end
main()
