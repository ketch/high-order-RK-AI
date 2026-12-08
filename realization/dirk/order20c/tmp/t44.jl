# t44.jl SEED SECONDS OUT JOINED.. (j44.jl: z (48) | exl) : ten tree equations of order 21 with 44 stages by natnewt (natN.jl) from a walk in the family F44 = 0; output z | exl
include("../joint44.jl"); include("../natN.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1); Z = [(v = parse.(Float64,split(l)); (v[1:48],Int[],Int(v[49]))) for f in ARGS[4:end] for l in eachline(f)]
nodes(z, Q) = (N = nodesV(h18(f64(z[1:17]))); (N[1], [N[2];reverse(f64(Q.y))]))
lsepn(n) = sep(n[[1;5:length(n)-4;length(n)]])          # without stages 2..4 and 2'..4'
function okz(z, o; s0=1e-4, big=40.); maximum(abs,f64(z))<big || return false; Q = trycatch(()->live44(z)); Q===nothing && return false; N = trycatch(()->nodes(z,Q)); N!==nothing && N[1]>0 && lsepn(N[2])>s0; end
function merit(z, o); Q = live44(z); N = nodes(z,Q); N[1]>0 || return Inf; b = abs.([Q.b1;Q.eta]); n = N[2]; .15*sum(log(1+(1e-2/x)^2) for x in b)+.3*log(1+maximum(b))+log(1+(.01/lsepn(n))^2)+.2*sum(max(0,abs(y-.5)-.8)^2 for y in n)+.02*sum(max.(0,abs.(z).-2).^2); end
"size of G relative to its terms"
relG(Q) = (b = [Q.b1;Q.eta]; X = [[i==a ? 1. : 0. for i in 1:5, a in 2:5];-Q.rho[:,2:5]./Q.eta]; Y = sqrt.(abs.(b)).*X; F = svd(Y); U = F.U; norm(U'*(sign.(b).*U)))
function main()
    io = open(ARGS[3],"a"); t0 = time(); n = ns = 0; fin = Float64[]; tl = time(); cur = [(z,o,ex,trycatch(()->merit(z,o))) for (z,o,ex) in Z]; cur = [c for c in cur if c[4]!==nothing && isfinite(c[4])]; println("starts ",length(Z)," usable ",length(cur)); flush(stdout)
    while time()-t0<tmax
        if time()-tl>30; tl = time(); println("t ",round(time()-t0)," runs ",n," sol ",ns," |c| ",round.(first(sort(fin),5),sigdigits=2)," merit ",round.(first(sort([c[4] for c in cur]),3),digits=1)); flush(stdout); end
        i = rand(rng,1:length(cur)); z,o,ex,m = cur[i]; F(z) = F44(z;exl=ex); st = .05
        for _ in 1:15; a = trycatch(()->proj(F,z+tang(F,z,RK44)*(st*randn(rng,48-RK44)),RK44;tol=1e-10)); (a!==nothing && a[2]) || (st /= 1.5; continue); m2 = trycatch(()->merit(a[1],o)); if m2!==nothing && isfinite(m2) && m2<m+.3; z = a[1]; m = m2; st *= 1.3; else st /= 1.3; end; end; cur[i] = (z,o,ex,m)
        n += 1; g(z) = raw10(live44(z)); s0 = min(1e-4,lsepn(nodes(z,live44(z))[2])/5); run() = natnewt(F,g,DD.(z),RK44;good=z->okz(z,o;s0=s0),tmax=60.,maxit=60,smax=.4,pr=n<=2); r = n==1 ? run() : trycatch(run); r===nothing && continue; push!(fin,r[2])
        n<=12 && (Q = live44(f64(r[1])); b = [Q.b1;Q.eta]; @printf("run %d it %d |c| %.1e negative %d rel %.1e |b| %.0e..%.0e\n",n,r[3],r[2],sum(b.<0),relG(Q),minimum(abs,b),maximum(abs,b)); flush(stdout)); r[2]<1e-11 || continue; ns += 1; Q = live44(r[1]); b = f64([Q.b1;Q.eta]); N = nodes(r[1],Q); println(io,join([string.(r[1]);string(ex)]," ")); flush(io)
        @printf("SOL %d run %d it %d |c| %.0e sep %.0e |b| %.0e..%.0e mom %.0e sv %s\n  nodes %s\n",ns,n,r[3],r[2],sep(N[2]),minimum(abs,b),maximum(abs,b),maximum(abs,f64(consist21(Q))),string(round.(r[4][end-2:end],sigdigits=2)),string(round.(N[2],digits=3))); flush(stdout)
    end
    println("end runs ",n," sol ",ns)
end
main()
