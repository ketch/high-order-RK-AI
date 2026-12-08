# zs.jl SEED SECONDS LIVE : range of the tree sum S = sum b t^2 / sum |b| t^2 over k3', k4' along a walk in the 8-parameter family of live zeros (43 stages, without left end)
include("../pat43.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1)
function main()
    Z = [[parse.(Float64,split(l));.1;.15] for l in eachline(ARGS[3])]; t0 = time(); n = nc = 0
    while time()-t0<tmax
        i = rand(rng,eachindex(Z)); q = Z[i]; a = trycatch(()->proj(f43,q+tang(f43,q,RK43)*(.03*randn(rng,8)),RK43;tol=1e-10)); (a===nothing || !a[2] || maximum(abs,a[1])>20) && continue; q = a[1]
        V = Float64[]; for _ in 1:40; k = (.01 .+.8rand(rng,2)).*rand(rng,[-1,1],2); v = trycatch(()->tree43(live43([q[1:27];k]))); (v===nothing || !isfinite(v)) || push!(V,v); end; isempty(V) && continue; Z[i] = q; n += 1; s = any(>(0),V) && any(<(0),V); nc += s; n%10==1 && (@printf("%d zero %d S from %.2e to %.2e, points with a change of sign %d; left nodes %s\n",n,i,minimum(V),maximum(V),nc,string(round.(q[1:5],digits=3))); flush(stdout))
    end
    println("end ",n," with change of sign ",nc)
end
main()
