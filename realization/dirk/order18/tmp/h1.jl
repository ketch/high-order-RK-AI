# h1.jl SEED SECONDS OUT CAND(x2 output) POOL.. : zeros with a real right end; output z (23)
include("../fullS.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); rd(f) = [parse.(Float64,split(l)) for l in eachline(f)]; BLAS.set_num_threads(1)
med(v) = sort(v)[length(v)÷2+1]
function gn(z)
    r = fl(z); n = norm(r)
    for it in 1:25
        n<1e-11 && return z,n,1; S = svd(ForwardDiff.jacobian(fl,z)); d = -S.V[:,1:RK]*((S.U[:,1:RK]'*r)./S.S[1:RK]); nd = norm(d); nd>.3 && (d *= .3/nd); ok = false
        for h in 0:6; z2 = z+d/2^h; r2 = fl(z2); n2 = norm(r2); if isfinite(n2) && n2<n*(1-.1/2^h); z = z2; r = r2; n = n2; ok = true; break; end; end
        ok || break
    end
    n<1e-9 && return z,n,1; res = n; for ch in 1:6; z,res,it = lm(fl,z;maxit=20,stepmax=.2); (res<1e-11 || it<20 || maximum(abs,z)>20 || (ch==3 && res>.02)) && break; end; z,res,res<1e-9 ? 2 : 3
end
function main()
    C = rd(ARGS[4]); P = reduce(vcat,rd.(ARGS[5:end])); t0 = time(); io = open(ARGS[3],"a"); n = 0; tr = 0; nr = 0; PG = hc([p[11:16] for p in P]); w = [1/(.05+med(abs.(PG[i,:]))) for i in 1:6]; best = Float64[]; cnt = [0,0,0]
    cand = Tuple{Float64,Int,Int}[]; for i in eachindex(C); d = vec(sum(abs2,w.*(PG.-C[i][14:19]);dims=1)); for j in partialsortperm(d,1:4); push!(cand,(d[j],i,j)); end; end; sort!(cand); println("cand ",length(C)," pool ",length(P)," distances ",[round(sqrt(cand[min(k,end)][1]),sigdigits=2) for k in (1,10,100,1000)]); flush(stdout)
    cand = cand[1:min(end,20000)]; length(cand)>2000 && (cand = shuffle(rng,cand))
    for (d,i,j) in cand
        time()-t0>tmax && break; p = P[j]; z = [C[i][1:11];p[1:2];.1;.15;p[3:10]]; tr += 1; a = trycatch(()->gn(z)); a===nothing && continue; z,res,wh = a; cnt[wh] += 1; push!(best,res); (res<1e-9 && maximum(abs,z)<15) || continue
        sv = svdvals(ForwardDiff.jacobian(fl,z)); sv[16]>1e-6 || continue; nr += 1; Q = trycatch(()->live(z)); Q===nothing && continue; s = sep(allnodes(Q)); n += 1; m,bt = consist(Q)
        n<=15 && @printf("LIN %d try %d d %.1e res %.0e sep %.0e mom %.0e bt %.0e err %.0e T %s\n   eta %.0e..%.0e nodes %s sv %s\n",n,tr,sqrt(d),res,s,maximum(abs,m),maximum(abs,bt)/maximum(abs,Q.tr),Q.err,string(round.(precond(Q)*raw4(z;Q=Q),digits=3)),minimum(abs,Q.eta),maximum(abs,Q.eta),string(round.(allnodes(Q),digits=3)),string(round.(sv[15:18],sigdigits=2)))
        s>1e-4 && println(io,join(z," ")); flush(io); flush(stdout)
    end
    b = sort(best); println("gn, lm, none ",cnt," tries ",tr," regular ",nr," zeros ",n," best nonzero ",round.(first(filter(>(1e-9),b),5),sigdigits=2))
end
main()
