# f1.jl SEED SECONDS OUT SOLS : walk in the 3-parameter family of solutions of the live system (fl and the four tree equations, rank 20), bounded merit; output z (23)
include("../newtS.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1)
function merit(z); Q = live(z); e = abs.([Q.b1;Q.eta]); s = allnodes(Q); d = sep(s); .15*sum(log(1+(1e-2/x)^2) for x in e)+.3*log(1+maximum(e))+.5*log(1+(.02/d)^2)+.02*sum(max.(0,abs.(z).-2).^2); end
function main()
    Z = [parse.(Float64,split(l)) for l in eachline(ARGS[4])]; t0 = time(); io = open(ARGS[3],"a"); cur = [(merit(z),z) for z in Z]; m0 = [c[1] for c in cur]; st = fill(.03,length(Z)); n = 0; k = 0; println("merit ",round.(m0,digits=1)); flush(stdout); tl = time()
    while time()-t0<tmax
        i = rand(rng,1:length(cur)); m,z = cur[i]; k += 1; P = precond(live(z)); f(x) = [fl(x);P*raw4(x)]
        a = trycatch(()->(Nt = tang(f,z,20); proj(f,z+Nt*(st[i]*randn(rng,3)),20))); if a===nothing || !a[2]; st[i] = max(st[i]/2,1e-5); continue; end; m2 = trycatch(()->merit(a[1])); (m2===nothing || !isfinite(m2)) && continue
        if m2<m || (m2<m0[i]+4 && rand(rng)<exp(-(m2-m)/.5)); cur[i] = (m2,a[1]); st[i] = min(st[i]*1.4,.5); n += 1; println(io,join(a[1]," ")); flush(io); else st[i] = max(st[i]*.8,1e-5); end
        if time()-tl>15; tl = time(); println("t ",round(time()-t0)," steps ",k," accepted ",n," merit ",round.([c[1] for c in cur],digits=1)," step ",round.(st,sigdigits=1)," x ",[round.(c[2][1:4],digits=2) for c in cur]); flush(stdout); end
    end
end
main()
