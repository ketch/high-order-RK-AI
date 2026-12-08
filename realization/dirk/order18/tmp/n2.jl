# n2.jl SEED SECONDS OUT ZEROS.. : as n1.jl, but first a walk that improves the quality (weights, node distances), and up to 100 Newton steps; prints the history of the best runs
include("../newtS.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); rd(f) = [parse.(Float64,split(l)) for l in eachline(f)]; BLAS.set_num_threads(1)
tcl(z) = trycatch(()->live(z))
function qual(z); maximum(abs,z)<12 || return -Inf; Q = tcl(z); Q===nothing && return -Inf; b = [Q.b1;Q.eta]; nd = allnodes(Q); maximum(abs.(nd.-.5))<2.5 || return -Inf; s = min(log10(sep(nd)),-1.5)+sum(min.(log10.(abs.(b)./maximum(abs,b)).+2,0))/3; isfinite(s) ? s : -Inf; end
function walk(z, q, n; hot=.2)
    st = .08; for k in 1:n; a = trycatch(()->(N = tang(fl,z,RK); d = N*randn(rng,size(N,2)); proj(fl,z+d*st*rand(rng)/norm(d),RK))); (a===nothing || !a[2]) && (st = max(st*.8,1e-3); continue); q2 = qual(a[1]); if q2>q-hot*rand(rng)^3; z = a[1]; q = q2; st = min(st*1.3,.3); else; st = max(st*.9,1e-3); end; end; z, q
end
function main()
    Z = reduce(vcat,rd.(ARGS[4:end])); t0 = time(); io = open(ARGS[3],"a"); n = 0; ns = 0; fin = Float64[]; pool = [(qual(z),z) for z in Z]; pool = filter(a->isfinite(a[1]),pool); println("start ",length(Z)," usable ",length(pool)," quality ",round.(sort([a[1] for a in pool],rev=true)[1:min(end,5)],digits=1)); flush(stdout)
    pool = [reverse(walk(z,q,60)) for (q,z) in pool]; println("after walk ",round.(sort([a[1] for a in pool],rev=true),digits=1)," t ",time()-t0); flush(stdout); tl = time()
    while time()-t0<tmax
        i = rand(rng,1:length(pool)); q,z = pool[i]; z,q = walk(z,q,12); pool[i] = (q,z); n += 1; a = trycatch(()->newtS(z;maxit=100,good=z->qual(z)>q-12)); a===nothing && continue; z2,r,it,D = a; push!(fin,r)
        if time()-tl>30; tl = time(); println("t ",round(time()-t0)," runs ",n," sol ",ns," quality ",round.(sort([a[1] for a in pool],rev=true)[1:min(end,4)],digits=1)," r ",round.(first(sort(filter(>(1e-9),fin)),4),sigdigits=2)," median ",round(sort(fin)[end÷2+1],sigdigits=2)); flush(stdout); end; r<1e-9 || continue
        Q = live(z2); ns += 1; m,bt = consist(Q); b = [Q.b1;Q.eta]; println(io,join(z2," ")); flush(io)
        ns<=15 && (@printf("SOL %d n %d it %d r %.0e q %.1f sep %.0e |b| %.0e..%.0e mom %.0e bt %.0e sv %s\n  nodes %s\n",ns,n,it,r,qual(z2),sep(allnodes(Q)),minimum(abs,b),maximum(abs,b),maximum(abs,m),maximum(abs,bt),string(round.(svdvals(D),sigdigits=2)),string(round.(allnodes(Q),digits=3))); flush(stdout))
    end
    println("runs ",n," solutions ",ns," best nonzero ",round.(first(sort(filter(>(1e-9),fin)),5),sigdigits=2))
end
main()
