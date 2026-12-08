# qp.jl SEED SECONDS OUT INPUT.. (w (53) or z (45) | merit) : five tree equations of order 22, 47 stages.  Random starts, descent for the distance dlog (desD in dbl22.jl), then nat64, then natmet in double-double arithmetic.  Output w (53), input of build47.jl
using Random, Printf; rng = MersenneTwister(parse(Int,ARGS[1])); include("../dbl22.jl"); BLAS.set_num_threads(1); tmax = parse(Float64,ARGS[2]); ef(n,d) = parse(Float64,get(ENV,n,d)); WD[] = ef("WD","2"); WP[] = ef("WP","1"); B0[] = ef("B0","100"); B1[] = ef("B1","20"); S0[] = ef("S0",".003"); S1[] = ef("S1",".0015"); const PMAX = ef("PMAX","8"); 
function finish(z, io, ns)
    WHY .= 0;  open(ARGS[3]*".cand","a") do f; println(f,join([z;0.]," ")); end; r = trycatch(()->natDD(DD.(z);good=goodfrom(z),tmax=ns==0 && FIRST[] ? 200. : 25.)); r===nothing && return false; println("  double-double |c| ",r[2]," it ",r[3]," rejected ",WHY); flush(stdout); r[2]<1e-12 || return false; x = r[1]; Q = lv(x); b = f64([Q.b1;Q.eta]); nd = [ln(x)[2];f64(reverse(Q.y))]; println(io,join(string.(wofz(x))," ")); flush(io)
    @printf("SOL %d |c| %.0e sep %.0e |b| %.0e..%.0e mom %.0e sums %.0e sv %s\n  nodes %s\n",ns+1,r[2],sep(nd),minimum(abs,b),maximum(abs,b),Float64(maximum(abs,consist47(Q)[1])),wh(Q),string(round.(r[4],sigdigits=2)),string(round.(nd,digits=3))); flush(stdout); true
end
const FIRST = Ref(true)
"one random step of length st in the metric"
function rstep(z, st); setz!(z); T = newt64(z); T===nothing && return z; d = randn(rng,NP); d *= st/norm(d); a = mv64t(z,T.N*d,T.G); a!==nothing && trycatch(()->goodfrom(z)(a))===true ? a : z; end
function main()
    t0 = tl = time(); io = open(ARGS[3],"a"); Z = Vector{Float64}[]; for f in ARGS[4:end], l in eachline(f); s = split(l); length(s)==46 && parse(Float64,s[46])<PMAX && push!(Z,parse.(Float64,s[1:45])); end; W = [f for f in ARGS[4:end] if length(split(readline(f)))==53]; isempty(W) || append!(Z,load64(W)); println("zeros ",length(Z)); flush(stdout); n = ns = nn = 0; fin = Float64[]; fc = Float64[]
    while time()-t0<tmax
        if time()-tl>60; tl = time(); f = sort(fin); g = sort(filter(isfinite,fc)); println("t ",round(time()-t0)," runs ",n," D ",round.(f[max.(1,round.(Int,length(f)*[0.,.05,.25,.5]))],sigdigits=2)," Newton ",nn," |c| ",round.(first(g,5),sigdigits=2)," sol ",ns); flush(stdout); end
        i = rand(rng,1:length(Z)); z = Z[i]; a = trycatch(()->rstep(rstep(rstep(z,.4),.4),.4)); a===nothing && continue; z = a;  d = something(trycatch(()->dis(z)),Inf); for _ in 1:((isfinite(d) && rand(rng)<.7) ? 0 : 40); y = rand(rng)<.5 ? rkw!(copy(z)) : [z[1:43];z[44:45]+.1randn(rng,2)]; q = trycatch(()->dis(y)); (q===nothing || !isfinite(q)) && continue; d = q; z = y; rand(rng)<.3 && break; end; isfinite(d) || continue
        n += 1; t1 = time(); gd = goodfrom(z); m0 = merit(z); r = trycatch(()->desD(z;good=gd,pr=false,tmax=n==1 ? 90. : 12.)); r===nothing && continue; push!(fin,r[2]); b = trycatch(()->(Q = lv(r[1]); extrema(abs.([Q.b1;Q.eta])))); n<=60 && (println("run ",n," zero ",i," D ",round(d,sigdigits=2)," -> ",round(r[2],sigdigits=3)," penalty ",round(r[3],sigdigits=3)," it ",r[4]," rejected ",r[5]," time ",round(time()-t1,digits=1)," merit ",round(m0,digits=1)," -> ",round(something(trycatch(()->merit(r[1])),NaN),digits=1)," |b| ",b," sep ",round(sep(alln(lv(r[1]))),sigdigits=2)); flush(stdout)); r[2]<1 || continue
        nn += 1; x = r[1]; r = trycatch(()->nat64(x;good=goodfrom(x),tmax=nn==1 ? 90. : 8.,nmax=25.)); r===nothing && continue; push!(fc,r[2]); (nn<=200 || r[2]<.1) && (println("   Newton |c| -> ",round(r[2],sigdigits=3)," it ",r[3]," rejected ",r[4]); flush(stdout)); r[2]<.7 && (ok = finish(r[1],io,ns); FIRST[] = false; ok) && (ns += 1)
    end
    println("end runs ",n," sol ",ns)
end
main()
