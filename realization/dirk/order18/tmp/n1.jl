# n1.jl SEED SECONDS OUT ZEROS.. : walks in the 7-parameter family, then newtS for the four tree equations; output z (23)
include("../newtS.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); rd(f) = [parse.(Float64,split(l)) for l in eachline(f)]; BLAS.set_num_threads(1)
tcl(z) = trycatch(()->live(z))
"quality: node separation and smallest weight (logarithms)"
function qual(z); maximum(abs,z)<12 || return -Inf; Q = tcl(z); Q===nothing && return -Inf; b = [Q.b1;Q.eta]; nd = allnodes(Q); maximum(abs.(nd.-.5))<2.5 || return -Inf; s = log10(sep(nd))+.5log10(minimum(abs,b)/maximum(abs,b)); isfinite(s) ? s : -Inf; end
function main()
    Z = reduce(vcat,rd.(ARGS[4:end])); t0 = time(); io = open(ARGS[3],"a"); n = 0; ns = 0; fin = Float64[]; pool = [(qual(z),z) for z in Z]; pool = filter(a->isfinite(a[1]),pool); println("start ",length(Z)," usable ",length(pool)," quality ",round.(sort([a[1] for a in pool],rev=true)[1:min(end,5)],digits=1)); flush(stdout)
    while time()-t0<tmax
        q,z = rand(rng,pool)
        for st in 1:rand(rng,3:12)
            a = trycatch(()->(N = tang(fl,z,RK); d = N*randn(rng,size(N,2)); proj(fl,z+d*(.02+.12rand(rng))/norm(d),RK))); (a===nothing || !a[2]) && continue; q2 = qual(a[1]); if q2>q-.3*rand(rng); z = a[1]; q = q2; end
        end
        if length(pool)<400; push!(pool,(q,z)); else; i = rand(rng,1:length(pool)); pool[i][1]<q+.5 && (pool[i] = (q,z)); end
        n += 1; a = trycatch(()->newtS(z;maxit=40,good=z->qual(z)>-9)); a===nothing && continue; z2,r,it,D = a; push!(fin,r); n<=3 && (println(n," ",it," ",r," ",q," ",time()-t0); flush(stdout)); r<1e-9 || continue
        Q = live(z2); ns += 1; m,bt = consist(Q); b = [Q.b1;Q.eta]; println(io,join(z2," ")); flush(io)
        ns<=12 && (@printf("SOL %d n %d it %d r %.0e q %.1f sep %.0e |b| %.0e..%.0e mom %.0e bt %.0e sv %s\n  nodes %s\n",ns,n,it,r,qual(z2),sep(allnodes(Q)),minimum(abs,b),maximum(abs,b),maximum(abs,m),maximum(abs,bt),string(round.(svdvals(D),sigdigits=2)),string(round.(allnodes(Q),digits=3))); flush(stdout))
    end
    println("runs ",n," solutions ",ns," best nonzero ",round.(first(sort(filter(>(1e-9),fin)),5),sigdigits=2))
end
main()
