# qo.jl SEED SECONDS OUT INPUT.. (w (53) or z (45) | merit) : five tree equations of order 22, 47 stages.  Walk with decreasing temperature that lowers log(dlog) (dbl22.jl) + WM*merit; from its best points nat64, then natmet in double-double arithmetic.  Output w (53), input of build47.jl
using Random, Printf; rng = MersenneTwister(parse(Int,ARGS[1])); include("../dbl22.jl"); BLAS.set_num_threads(1); tmax = parse(Float64,ARGS[2]); const WM = parse(Float64,get(ENV,"WM","0.05")); const KM = parse(Int,get(ENV,"KM","1500"))
function finish(z, io, ns)
    r = trycatch(()->natmet(Fz,w->raw5(lv(w)),phi,DD.(z),RZ;hook=setz!,good=goodfrom(z),tmax=60.,maxit=40)); r===nothing && return false; println("  double-double |c| ",r[2]," it ",r[3]); r[2]<1e-12 || return false; x = r[1]; Q = lv(x); b = f64([Q.b1;Q.eta]); nd = [ln(x)[2];f64(reverse(Q.y))]; println(io,join(string.(wofz(x))," ")); flush(io)
    @printf("SOL %d |c| %.0e sep %.0e |b| %.0e..%.0e mom %.0e sums %.0e sv %s\n  nodes %s\n",ns+1,r[2],sep(nd),minimum(abs,b),maximum(abs,b),Float64(maximum(abs,consist47(Q)[1])),wh(Q),string(round.(r[4],sigdigits=2)),string(round.(nd,digits=3))); flush(stdout); true
end
"one random step of length st in the metric"
function rstep(z, st); setz!(z); T = newt64(z); T===nothing && return z; d = randn(rng,NP); d *= st/norm(d); a = mv64t(z,T.N*d,T.G); a!==nothing && trycatch(()->goodfrom(z)(a))===true ? a : z; end
metN(z, G) = (E = ForwardDiff.jacobian(c->phi(z+G.N*c),zeros(NP)); all(isfinite,E) ? G.N/cholesky(Symmetric(E'*E+I)).U : nothing)
dis(z) = (V = vecs(lv(z)); all(isfinite,V) ? dlog(V)[1] : Inf)
function main()
    t0 = time(); io = open(ARGS[3],"a"); Z = Vector{Float64}[]; for f in ARGS[4:end], l in eachline(f); s = split(l); length(s)==46 && push!(Z,parse.(Float64,s[1:45])); end; W = [f for f in ARGS[4:end] if length(split(readline(f)))==53]; isempty(W) || append!(Z,load64(W)); println("zeros ",length(Z)); flush(stdout); n = ns = nc = 0; fin = Float64[]
    while time()-t0<tmax
        i = rand(rng,1:length(Z)); z = Z[i]; a = trycatch(()->rstep(rstep(z,.5),.5)); a===nothing && continue; z = a; c = Tuple{Float64,Vector{Float64}}[]; for _ in 1:60; y = rkw!(copy(z)); d = trycatch(()->dis(y)); d===nothing || push!(c,(d,y)); end; isempty(c) && continue; sort!(c,by=first); c = c[isfinite.(first.(c))]; isempty(c) && continue
        d,z = c[rand(rng,1:min(end,10))]; nc += 1; t1 = time(); d0 = d; setz!(z); m = merit(z); m0 = m; en(d,m) = log(d)+WM*m; E = en(d,m); G = pinvF(Fz,z,RZ); N = trycatch(()->metN(z,G)); N===nothing && continue; st = .1; dir = randn(rng,NP); last = .7; h = Float64[]; ac = 0; nr = 0; gd = goodfrom(z)
        for k in 1:KM
            tp = .3*(1-k/KM)^2+.003; j = rand(rng)<.15; if j; y = copy(z); rand(rng)<.8 ? (y[44:45] += .1*rand(rng)^2*randn(rng,2)) : rkw!(y); else; e = rand(rng)<.5 ? dir : randn(rng,NP); e *= st/norm(e); y = pr64t(z+N*e,G); end
            ok = false; if y!==nothing && trycatch(()->gd(y))===true; d2 = trycatch(()->dis(y)); if d2!==nothing && isfinite(d2); m2 = merit(y); E2 = en(d2,m2); ok = E2<E || rand(rng)<exp((E-E2)/tp); end; end
            if ok; dz = y-z; z = y; d = d2; m = m2; E = E2; ac += 1; if !j; trycatch(()->setz!(z)); G2 = trycatch(()->pinvF(Fz,z,RZ)); G2===nothing && break; G = G2; N2 = trycatch(()->metN(z,G)); N2===nothing && break; N = N2; dir = N\dz; st = min(1.4st,1.5); end; else; j || (st = max(.8st,1e-3)); dir = randn(rng,NP); end
            k%(KM÷10)==0 && push!(h,d)
            if (ok && d<last) || k==KM; last = .7d; n += 1; nr += 1; r = trycatch(()->nat64(z;good=gd,tmax=15.)); trycatch(()->setz!(z)); r===nothing && continue; push!(fin,r[2]); (n<=40 || r[2]<.1) && (println("   run ",n," distance ",round(d,sigdigits=2)," |c| -> ",round(r[2],sigdigits=3)," it ",r[3]," rejected ",r[4]); flush(stdout)); r[2]<.05 && finish(r[1],io,ns) && (ns += 1; break); end
        end
        f = sort(filter(isfinite,fin)); println("chain ",nc," zero ",i," distance ",round(d0,sigdigits=2)," -> ",round(d,sigdigits=2)," history ",round.(h,sigdigits=2)," merit ",round(m0,digits=1)," -> ",round(m,digits=1)," accepted ",ac," st ",round(st,sigdigits=2)," time ",round(time()-t1)," t ",round(time()-t0)," runs ",n," |c| ",round.(first(f,4),sigdigits=2)," sol ",ns); flush(stdout)
    end
    println("end runs ",n," sol ",ns)
end
main()
