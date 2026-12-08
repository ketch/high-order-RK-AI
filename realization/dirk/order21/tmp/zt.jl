# zt.jl SEED SECONDS OUT JOINED.. (zj.jl) : the tree equation sum b t^2 = 0 of 43 stages.  k3', k4' enter only this equation, so for a joint zero its sign is scanned over (k3',k4') and a zero found by bisection; between scans a walk in the family.  Output w (45)
include("../joint43.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1)
tr(w, k) = trycatch(()->tree43(live43([w[1:27];k])))
function scan(w, n)
    K = [(.01 .+.8rand(rng,2)).*rand(rng,[-1,1],2) for _ in 1:n]; V = [(v = tr(w,k); v===nothing || !isfinite(v) ? NaN : v) for k in K]; ok = findall(!isnan,V); isempty(ok) && return nothing,0.,0.; p = [i for i in ok if V[i]>0]; m = [i for i in ok if V[i]<0]; lo,hi = extrema(V[ok]); (isempty(p) || isempty(m)) && return nothing,lo,hi; out = Vector{Float64}[]
    for _ in 1:6; a = K[rand(rng,p)]; b = K[rand(rng,m)]; for _ in 1:60; c = (a+b)/2; v = tr(w,c); (v===nothing || !isfinite(v)) && break; v>0 ? (a = c) : (b = c); end; c = (a+b)/2; v = tr(w,c); (v!==nothing && abs(v)<1e-6) && push!(out,[w[1:27];c;w[30:45]]); end
    out,lo,hi
end
function main()
    W = reduce(vcat,[[parse.(Float64,split(l)) for l in eachline(f)] for f in ARGS[4:end] if isfile(f)]); io = open(ARGS[3],"a"); t0 = time(); n = ns = 0; println("joint zeros ",length(W)); flush(stdout)
    while time()-t0<tmax && ns<200
        n += 1; i = n<=length(W) ? n : rand(rng,eachindex(W)); w = W[i]; if n>length(W); a = trycatch(()->proj(FJ43,w+tang(FJ43,w,RJ43)*(.05*randn(rng,45-RJ43)),RJ43;tol=1e-10)); (a!==nothing && a[2] && maximum(abs,a[1])<30) || continue; w = a[1]; d,nl = leftn43(w); d>0 && sep(nl[[1;5:21]])>1e-5 || continue; W[i] = w; end
        S,lo,hi = scan(w,n==1 ? 40 : 60); n<=40 && (@printf("point %d tree between %.4f and %.4f\n",i,lo,hi); flush(stdout)); S===nothing && continue
        for s in S; Q = live43(s[1:29]); b = [Q.b1;Q.eta]; nl = leftn43(s)[2]; ns += 1; println(io,join(s," ")); flush(io); ns<=20 && (@printf("SOL %d point %d tree %.0e sep %.0e |b| %.0e..%.0e k3',k4' %s t^2 terms %s\n",ns,i,tree43(Q),sep([nl;Q.y]),minimum(abs,b),maximum(abs,b),string(round.(s[28:29],digits=3)),string(round.(Q.b1.*Q.t.^2,sigdigits=2))); flush(stdout)); end
    end
    println("end points ",n," solutions ",ns)
end
main()
