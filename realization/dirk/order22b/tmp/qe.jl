# qe.jl SEED SECONDS OUT SEC1 JOINED.. : good starting points: for every joint zero w (53) a long walk (SEC1 seconds, double precision, temperature falling to 0) in the 10-parameter family that lowers the merit function of tree22.jl.  Output z (45) | merit, every time the merit has fallen by 1 and at the end
using Random, Printf; rng = MersenneTwister(parse(Int,ARGS[1])); include("../dbl22.jl"); BLAS.set_num_threads(1); tmax = parse(Float64,ARGS[2]); const S1 = parse(Float64,ARGS[4])
function main()
    t0 = time(); io = open(ARGS[3],"a"); Z = shuffle(rng,load64(ARGS[5:end])); println("zeros ",length(Z)); flush(stdout)
    for (i,z) in enumerate(Z)
        time()-t0>tmax && break; trycatch(()->setz!(z)); m = trycatch(()->merit(z)); m===nothing && continue; G = trycatch(()->pinvF(Fz,z,RZ)); G===nothing && continue; E = trycatch(()->ForwardDiff.jacobian(c->phi(z+G.N*c),zeros(NP))); E===nothing && continue; met(G,E) = G.N/cholesky(Symmetric(E'*E+.1I)).U; N = met(G,E); m0 = m; mw = m; st = .1; dir = randn(rng,NP); n = ac = 0; t1 = time(); zb = z; mb = m
        while time()-t1<S1
            n += 1; tp = .3*(1-(time()-t1)/S1)^2+1e-3; d = rand(rng)<.6 ? dir : randn(rng,NP); d = d/norm(d)*st*sqrt(NP); y = pr64t(z+N*d,G); m2 = y===nothing || ln(y)[1]<=0 ? nothing : trycatch(()->merit(y)); y===nothing || trycatch(()->minimum(Float64[disc2(Fz0(y;full=true).K.m)]))===nothing && (m2 = nothing)
            if m2!==nothing && isfinite(m2) && (m2<m || rand(rng)<exp((m-m2)/tp)); dz = y-z; z = y; m = m2; ac += 1; st = min(1.4st,1.); trycatch(()->setz!(z)); G2 = trycatch(()->pinvF(Fz,z,RZ)); G2===nothing && break; G = G2; E = trycatch(()->ForwardDiff.jacobian(c->phi(z+G.N*c),zeros(NP))); (E===nothing || !all(isfinite,E)) && break; N2 = trycatch(()->met(G,E)); N2===nothing && break; N = N2; dir = N\dz; if m<mb; mb = m; zb = z; end; if m<mw-1; mw = m; println(io,join([z;m]," ")); flush(io); end; else; st = max(.75st,1e-4); dir = randn(rng,NP); end
        end
        println(io,join([zb;mb]," ")); flush(io); Q = trycatch(()->lv(zb)); Q===nothing && continue; e = abs.([Q.b1;Q.eta]); println("zero ",i," merit ",round(m0,digits=1)," -> ",round(mb,digits=2)," steps ",n," accepted ",ac," |b| ",round.(extrema(e),sigdigits=2)," sep ",round(sep(alln(Q)),sigdigits=2)," ",round(lsep(zb),sigdigits=2)," |z-z0| ",round(norm(zb-Z[i]),sigdigits=2)," t ",round(time()-t0)); flush(stdout)
    end
    println("end")
end
main()
