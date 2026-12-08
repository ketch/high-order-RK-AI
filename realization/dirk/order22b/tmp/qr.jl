# qr.jl SEED SECONDS OUT INPUT.. (w (53) or z (45) | number) : pool of good starting points for the tree equations: random steps, then descent for the penalty penv (weights above B0, close nodes; dbl22.jl) without the tree equations; the better point is kept.  Output z (45) | |p|
using Random, Printf; rng = MersenneTwister(parse(Int,ARGS[1])); include("../dbl22.jl"); BLAS.set_num_threads(1); tmax = parse(Float64,ARGS[2]); WD[] = 0.
rstep(z, st) = (setz!(z); G = pinvF(Fz,z,RZ); N = metN(z,G); N===nothing && return z; d = randn(rng,NP); d *= st/norm(d); a = mv64t(z,N*d,G); a!==nothing && trycatch(()->goodfrom(z)(a))===true ? a : z)
function main()
    t0 = time(); io = open(ARGS[3],"a"); Z = Vector{Float64}[]; for f in ARGS[4:end], l in eachline(f); s = split(l); length(s)==46 && push!(Z,parse.(Float64,s[1:45])); end; W = [f for f in ARGS[4:end] if length(split(readline(f)))==53]; isempty(W) || append!(Z,load64(W)); Z = shuffle(rng,Z); println("zeros ",length(Z)); flush(stdout); P = fill(Inf,length(Z)); n = 0
    while time()-t0<tmax
        i = n<length(Z) ? n%length(Z)+1 : rand(rng,sortperm(P)[1:max(1,end÷2)]); n += 1; z = Z[i]; p0 = P[i]; t = time(); if isfinite(P[i]); s = rand(rng,[.3,.7,1.5]); a = trycatch(()->(y = z; for _ in 1:3; y = rstep(y,s); end; rand(rng)<.5 ? rkw!(copy(y)) : y)); a===nothing && continue; z = a; end
        r = trycatch(()->desD(z;good=goodfrom(z),tmax=12.,maxit=60)); r===nothing && (isfinite(P[i]) || (P[i] = 1e3); continue); r[3]<P[i] || continue; P[i] = r[3]; Z[i] = r[1]; Q = lv(r[1]); println(io,join([r[1];r[3]]," ")); flush(io); println("zero ",i," |p| ",round(p0,sigdigits=3)," -> ",round(r[3],sigdigits=3)," it ",r[4]," rejected ",r[5]," |b| ",round.(extrema(abs.([Q.b1;Q.eta])),sigdigits=2)," sep ",round(sep(alln(Q)),sigdigits=2)," ",round(lsep(r[1]),sigdigits=2)," D ",round(something(trycatch(()->dis(r[1])),NaN),sigdigits=3)," merit ",round(merit(r[1]),digits=1)," time ",round(time()-t,digits=1)," t ",round(time()-t0)); flush(stdout)
    end
    println("end tries ",n," |p| ",round.(sort(P),sigdigits=3))
end
main()
