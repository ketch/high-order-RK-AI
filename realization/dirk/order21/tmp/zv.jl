# zv.jl SEED SECONDS OUT WALK [defl] : zeros of vis43 from points of the walk in the node family; output y (19)  (after va.jl)
include("../pat43.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1); rd(f) = [parse.(Float64,split(l)) for l in eachline(f)]
println("check of the criterion at real right ends: "); P0 = rd("pools/pool1.txt"); for _ in 1:4; w = nothing; while w===nothing; w = start(P0,rng); end; K = critV(V815(w[1:14])[2]); m = K.m; println("  ",round(norm(K.res),sigdigits=2)," trace ",m[1,1]+m[2,2]," x14+x15 ",w[13]+w[14]); end; flush(stdout)
"keeps y1 away from the nodes of 14', 15' (factor; their nodes are the roots of x^2-tr x+det)"
function fv(y); Y = vis43(y;full=true); m = Y.K.m; x = 1-y[12]; d = (m[1,1]-x)*(m[2,2]-x)-m[1,2]*m[2,1]; DF[] ? Y.res*sqrt(1+(1e-3/d)^2) : Y.res; end
const DF = Ref(length(ARGS)>4)
function main()
    Z = rd(ARGS[4]); io = open(ARGS[3],"a"); t0 = time(); n = nz = ng = 0; fin = Float64[]; tl = time()
    while time()-t0<tmax
        if time()-tl>20; tl = time(); println("t ",round(time()-t0)," starts ",n," zeros ",nz," good ",ng," best ",round.(first(sort(fin),4),sigdigits=2)); flush(stdout); end
        n += 1; y = [rand(rng,Z);unit(randn(rng,6))]; r = trycatch(()->lm(fv,y;maxit=100,tol=1e-12,stepmax=.2)); r===nothing && continue; push!(fin,r[2]); (r[2]<1e-10 && maximum(abs,r[1])<10) || continue; y = r[1]; nz += 1; Y = vis43(y;full=true); ab,x16,k16,e = nodV(Y); s = svdvals(ForwardDiff.jacobian(vis43,y)); a = [nodesZ(y[1:13]);ab;x16]; good = !any(isnan,ab) && sep(a)>1e-3 && e<1e-6 && maximum(abs.(a.-.5))<4; good && (ng += 1; println(io,join(y," ")); flush(io))
        (good ? ng<=10 : nz<=10) && (@printf("%s it %d res %.0e sep %.0e e16 %.0e k16 %.3f sv %s\n  nodes %s\n",good ? "GOOD" : "zero",r[3],r[2],sep(filter(!isnan,a)),e,k16,string(round.(s[12:16],sigdigits=1)),string(round.(a,digits=3))); flush(stdout))
    end
    println("end starts ",n," zeros ",nz," good ",ng)
end
main()
