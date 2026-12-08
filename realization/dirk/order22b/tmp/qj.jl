# qj.jl SEED SECONDS OUT INPUT.. (w (53) or z (45) | merit) : five tree equations of order 22, 47 stages.  Starting points: walk in the family, many random pairs (k3',k4'), chosen by the distance dlog (dbl22.jl); then nat64, then natDD in double-double arithmetic.  PLANT=1: right side = the sums at another point (distance DP in the metric, default 1).  Output w (53), input of build47.jl
using Random, Printf; rng = MersenneTwister(parse(Int,ARGS[1])); include("../dbl22.jl"); BLAS.set_num_threads(1); tmax = parse(Float64,ARGS[2]); const PLANT = get(ENV,"PLANT","0")=="1"; const DP = parse(Float64,get(ENV,"DP","1")); const LOWD = get(ENV,"LOWD","1")=="1"
const FIRST = Ref(true)
function finish(z, io, ns)
    WHY .= 0; open(ARGS[3]*".cand","a") do f; println(f,join([z;0.]," ")); end; r = trycatch(()->natDD(DD.(z);good=goodfrom(z),tmax=FIRST[] ? 250. : 25.)); FIRST[] = false; r===nothing && return false; println("  double-double |c| ",r[2]," it ",r[3]," rejected ",WHY); flush(stdout); r[2]<1e-12 || return false; x = r[1]; Q = lv(x); b = f64([Q.b1;Q.eta]); nd = [ln(x)[2];f64(reverse(Q.y))]; println(io,join(string.(wofz(x))," ")); flush(io)
    @printf("SOL %d |c| %.0e sep %.0e |b| %.0e..%.0e mom %.0e sums %.0e sv %s\n  nodes %s\n",ns+1,r[2],sep(nd),minimum(abs,b),maximum(abs,b),Float64(maximum(abs,consist47(Q)[1])),wh(Q),string(round.(r[4],sigdigits=2)),string(round.(nd,digits=3))); flush(stdout); true
end
"one random step of length st in the metric"
function rstep(z, st); setz!(z); T = newt64(z); T===nothing && return z; d = randn(rng,NP); d *= st/norm(d); a = mv64t(z,T.N*d,T.G); a!==nothing && trycatch(()->goodfrom(z)(a))===true ? a : z; end
function main()
    t0 = time(); io = open(ARGS[3],"a"); Z = Vector{Float64}[]; for f in ARGS[4:end], l in eachline(f); s = split(l); length(s)==46 && push!(Z,parse.(Float64,s[1:45])); end; W = [f for f in ARGS[4:end] if length(split(readline(f)))==53]; isempty(W) || append!(Z,load64(W)); println("zeros ",length(Z)); flush(stdout); n = ns = 0; fin = Float64[]; B = zeros(length(Z)); cnt = zeros(Int,length(Z)); tl = time()
    while time()-t0<tmax
        if time()-tl>60; tl = time(); f = filter(isfinite,fin); println("t ",round(time()-t0)," runs ",n," sol ",ns," |c| at the end ",round.(first(sort(f),5),sigdigits=2)," median ",isempty(f) ? 0 : round(sort(f)[end÷2+1],sigdigits=2)," infinite ",length(fin)-length(f)); flush(stdout); end
        i = rand(rng,1:length(Z)); (cnt[i]>0 && rand(rng)>B[i]/cnt[i]+.05) && continue; z = Z[i]; a = trycatch(()->rstep(rstep(z,.5),.5)); a===nothing && continue; z = a; Z[i] = z
        LOWD || (c = [(0.,rkw!(copy(z))) for _ in 1:2]); LOWD && (c = Tuple{Float64,Vector{Float64}}[]); for _ in 1:(LOWD ? 60 : 0); y = rkw!(copy(z)); Q = trycatch(()->lv(y)); Q===nothing && continue; V = vecs(Q); all(isfinite,V) || continue; push!(c,(dlog(V)[1],y)); end; isempty(c) && continue; B[i] += sum(q->q[1]<2,c)/length(c); cnt[i] += 1; sort!(c,by=first); c[1][1]<2.5 || continue
        for q in c[unique([1,rand(rng,1:min(end,6))])]; q[1]<2.5 || continue; n += 1; t = time(); y = q[2]; gd = goodfrom(y); if PLANT; x = trycatch(()->rstep(rstep(rstep(y,DP/2),DP/2),DP/2)); x===nothing && continue; tg = raw5(lv(x)); r = trycatch(()->nat64(y,w->raw5(lv(w))-tg;good=gd,tmax=15.,nmax=200.)); else; r = trycatch(()->nat64(y;good=gd,tmax=n==1 ? 90. : 8.,nmax=25.)); end; r===nothing && continue; push!(fin,r[2])
            (n<=60 || r[2]<.1) && (println("run ",n," zero ",i," distance ",round(q[1],sigdigits=2)," |c| -> ",round(r[2],sigdigits=3)," it ",r[3]," rejected ",r[4]," time ",round(time()-t,digits=1)); flush(stdout)); r[2]<(PLANT ? .05 : .7) || continue; if PLANT; ns += 1; else; finish(r[1],io,ns) && (ns += 1; Z[i] = r[1]); end; end
    end
    println("end runs ",n," sol ",ns," share of good pairs (k3',k4') ",round.(B./max.(cnt,1),digits=2))
end
main()
