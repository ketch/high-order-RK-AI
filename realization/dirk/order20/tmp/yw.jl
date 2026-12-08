# yw.jl SEED SECONDS OUT NODEZEROS.. : random walk in the 5-parameter family resY = 0 (39 stages) from its regular zeros; output z (12)
include("../patY.jl"); include("../walk.jl"); using Random
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1); rd(f) = [parse.(Float64,split(l)) for l in eachline(f)]
function mer(z); n = nodesY(z); a = z[8]+z[10]*z[9]; .5*log(1+(.03/sep(n))^2)+.3*sum(max(0,abs(x-.5)-.8)^2 for x in n)+.02*sum(abs2,z[8:10])+.1*log(1+(.02/a)^2); end
function main()
    Z = reduce(vcat,[rd(f) for f in ARGS[4:end]]); io = open(ARGS[3],"a"); t0 = time(); Z = filter(z->(s = svdvals(ForwardDiff.jacobian(resY,z)); s[7]>1e-7 && s[8]<.03s[7]),Z); println("regular ",length(Z)); flush(stdout); isempty(Z) && return; st = fill(.01,length(Z)); M = mer.(Z); n = a = 0; tl = time()
    while time()-t0<tmax
        i = rand(rng,eachindex(Z)); n += 1; z = Z[i]; r = trycatch(()->proj(resY,z+tang(resY,z,7)*(st[i]*randn(rng,5)),7;tol=1e-11)); if r===nothing || !r[2] || maximum(abs,r[1])>8; st[i] = max(.7st[i],1e-5); continue; end
        m = trycatch(()->mer(r[1])); (m===nothing || !isfinite(m)) && (st[i] = max(.8st[i],1e-5); continue)
        if m<M[i] || rand(rng)<exp(-(m-M[i])/.4); Z[i] = r[1]; M[i] = m; st[i] = min(1.2st[i],.2); a += 1; println(io,join(r[1]," ")); else st[i] = max(.9st[i],1e-5); end
        if time()-tl>20; tl = time(); flush(io); println("t ",round(time()-t0)," steps ",n," accepted ",a," merit ",round.(first(sort(M),5),digits=2)," step ",round.(first(sort(st,rev=true),3),sigdigits=2)," sep ",round.([sep(nodesY(z)) for z in Z[1:min(end,5)]],sigdigits=1)); flush(stdout); end
    end
    close(io); println("end ",n," ",a)
end
main()
