# pw.jl SEED SECONDS OUT JOINED.. : five tree equations of order 22 with 47 stages with natwalk (tree22.jl): four equations are solved and kept, the fifth is followed to a change of sign.  PLANT=1: right side = the sums at another point.  Output w (53), input of build47.jl
using Random, Printf; rng = MersenneTwister(parse(Int,ARGS[1])); include("../tree22.jl"); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1); const PLANT = get(ENV,"PLANT","0")=="1"
move(z, n, s) = (gd = goodfrom(z); setz!(z); for _ in 1:n; G = pinvF(Fz,f64(z),RZ); a = trycatch(()->projD(Fz,z+DD.(G.N*(s*randn(rng,NP))),RZ,G)); a!==nothing && a[2] && trycatch(()->gd(a[1]))===true && (z = a[1]); end; z)
function main()
    t0 = time(); io = open(ARGS[3],"a"); Z = prepare(ARGS[4:end],8.,t0+.2tmax); isempty(Z) && return; n = ns = 0; why = Dict{String,Int}()
    while time()-t0<tmax
        i = rand(rng,1:length(Z)); z = move(Z[i],rand(rng,0:5),.04); rand(rng)<.5 && (Z[i] = z); tg = zeros(DD,5); if PLANT; tg = raw5(lv(rk34!(move(z,6,.05)))); end; g(w) = raw5(lv(w))-tg
        c = Tuple{Float64,Vector{DD}}[]; for _ in 1:(PLANT ? 1 : 30); x = rk34!(copy(z)); r = trycatch(()->wh(lv(x))); (r===nothing || !isfinite(r)) && continue; push!(c,(r,x)); end; isempty(c) && continue; sort!(c,by=first); q = c[rand(rng,1:min(end,5))]; n += 1; t = time(); gd = trycatch(()->goodfrom(q[2])); gd===nothing && continue
        r = n==1 ? natwalk(q[2],g;good=gd,pr=true) : trycatch(()->natwalk(q[2],g;good=gd,pr=n<=4)); r===nothing && continue; k = split(r[3],",")[1]; why[k] = get(why,k,0)+1; (n<=40 || n%10==0) && (println("run ",n," zero ",i," sums ",round(q[1],sigdigits=2)," result ",round(r[2],sigdigits=2)," ",r[3]," time ",round(time()-t)," t ",round(time()-t0)," ",why); flush(stdout)); (startswith(r[3],"sign, steps") && r[2]<1e-12) || continue; ns += 1; PLANT && continue
        x = r[1]; Q = lv(x); b = f64([Q.b1;Q.eta]); nd = [ln(x)[2];f64(reverse(Q.y))]; println(io,join(string.(wofz(x))," ")); flush(io); @printf("SOL %d run %d |c| %.0e sep %.0e |b| %.0e..%.0e mom %.0e sums %.0e\n  nodes %s\n",ns,n,r[2],sep(nd),minimum(abs,b),maximum(abs,b),Float64(maximum(abs,consist47(Q)[1])),wh(Q),string(round.(nd,digits=3))); flush(stdout)
    end
    println("end runs ",n," sol ",ns," ",why)
end
main()
