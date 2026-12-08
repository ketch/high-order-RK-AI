# qd.jl SEED SECONDS OUT JOINED.. : five tree equations of order 22, 47 stages.  Random walk with decreasing temperature in the 10-parameter family of joint zeros that lowers the size |c| of the Newton correction itself (nat64 and natmet follow paths that end where the smallest singular value tends to 0; |c| contains this singular value).  Second version: the energy is the Kantorovich number h = 2|c2-(1-la)c|/(la^2|c|) (c2: simplified correction after the step la c), because |c| alone also tends to 0 at poles and other singular points.  From small |c| Newton's method in double precision, then double-double.  Output w (53), input of build47.jl
using Random, Printf; rng = MersenneTwister(parse(Int,ARGS[1])); include("../dbl22.jl"); BLAS.set_num_threads(1); tmax = parse(Float64,ARGS[2])
function kant(T, z, gd); la = min(1.,.5/T.n); for p in 0:2; a = pr64t(z+T.N*(la*T.c),T.G); if a!==nothing && trycatch(()->gd(a))===true; v = trycatch(()->raw5(lv(a))); v===nothing && return Inf; c2 = T.P(v); return 2*norm(c2+(la-1)*T.c)/(la^2*T.n)*2.0^p; end; la /= 3; end; 100.; end
en(T, z, gd) = T===nothing || !isfinite(T.n) ? Inf : (h = kant(T,z,gd); H[] = h; log(h+.1T.n)+WM*merit(z)); const H = Ref(0.); const WM = parse(Float64,get(ENV,"WM","0.05"))
function finish(z, io, ns)
    r = trycatch(()->natmet(Fz,w->raw5(lv(w)),phi,DD.(z),RZ;hook=setz!,good=goodfrom(z),tmax=60.,maxit=40)); r===nothing && return false; println("  double-double |c| ",r[2]," it ",r[3]); r[2]<1e-12 || return false; x = r[1]; Q = lv(x); b = f64([Q.b1;Q.eta]); nd = [ln(x)[2];f64(reverse(Q.y))]; println(io,join(string.(wofz(x))," ")); flush(io)
    @printf("SOL %d |c| %.0e sep %.0e |b| %.0e..%.0e mom %.0e sums %.0e sv %s\n  nodes %s\n",ns+1,r[2],sep(nd),minimum(abs,b),maximum(abs,b),Float64(maximum(abs,consist47(Q)[1])),wh(Q),string(round.(r[4],sigdigits=2)),string(round.(nd,digits=3))); flush(stdout); true
end
function main()
    t0 = tl = time(); io = open(ARGS[3],"a"); Z = load64(ARGS[4:end]); ME = Float64[]; for i in eachindex(Z); b = trycatch(()->better(DD.(Z[i]),6.)); b===nothing ? push!(ME,1e3) : (Z[i] = f64(b[1]); push!(ME,b[3])); time()-t0>.2tmax && break; end; Z = Z[eachindex(ME)]; p = ME.<sort(ME)[min(end,15)]+2; Z = Z[p]; println("zeros ",length(Z)," merit ",round.(ME,digits=1)); flush(stdout); ns = nc = 0; nn = Int[0,0]; best = Float64[]
    while time()-t0<tmax
        nc += 1; i = rand(rng,1:length(Z)); z = Z[i]; trycatch(()->setz!(z)); T = trycatch(()->newt64(z)); gd = goodfrom(z); E = trycatch(()->en(T,z,gd)); h = H[]; h0 = h; (T===nothing || E===nothing || !isfinite(E)) && continue; E0 = E; n0 = T.n; st = .05; dir = randn(rng,NP); ac = k = 0; mn = h; last = Inf; te = time(); K = 900; hist = Float64[]
        while k<K && time()-t0<tmax
            k += 1; tp = .4*(1-k/K)^2+.01; j = rand(rng)<.2; if j; y = copy(z); if rand(rng)<.5; y[44:45] += .05*randn(rng,2); else; y = f64(rk34!(DD.(y))); end; else; d = rand(rng)<.5 ? dir : randn(rng,NP); d = d/norm(d)*st*sqrt(NP); y = pr64t(z+T.N*d,T.G); end
            ok = y!==nothing && trycatch(()->gd(y))===true; if ok; T2 = trycatch(()->newt64(y)); E2 = trycatch(()->en(T2,y,gd)); h2 = H[]; ok = T2!==nothing && E2!==nothing && isfinite(E2) && (E2<E || rand(rng)<exp((E-E2)/tp)); end
            if ok; dz = y-z; z = y; E = E2; h = h2; trycatch(()->setz!(z)); T = trycatch(()->newt64(z)); T===nothing && break; j || (dir = T.N\dz); ac += 1; j || (st = min(1.4st,.5)); gd = goodfrom(z); else; j || (st = max(.8st,1e-3)); dir = randn(rng,NP); end
            k%100==0 && push!(hist,h); mn = min(mn,h)
            if ok && h<1.5 && h<.8last; last = h; nn[1] += 1; r = trycatch(()->nat64(z;good=gd,maxit=25,tmax=10.)); trycatch(()->setz!(z)); r===nothing && continue; nn[1]<=20 && (println("  Newton from h ",round(h,sigdigits=3)," |c| ",round(T.n,sigdigits=3)," -> ",round(r[2],sigdigits=3)," it ",r[3]," rejected ",r[4]); flush(stdout)); if r[2]<1e-5; nn[2] += 1; finish(r[1],io,ns) && (ns += 1; break); end; end
        end
        push!(best,mn); println("chain ",nc," zero ",i," |c| ",round(n0,sigdigits=3)," h ",round(h0,sigdigits=3)," smallest ",round(mn,sigdigits=3)," history ",round.(hist,sigdigits=2)," accepted ",ac," of ",k," |c| ",round(T.n,sigdigits=3)," merit ",round(trycatch(()->merit(z)),digits=1)," st ",round(st,sigdigits=2)," time ",round(time()-te)," t ",round(time()-t0)," Newton runs, converged ",nn," sol ",ns); flush(stdout)
    end
    println("end sol ",ns)
end
main()
