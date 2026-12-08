# v1.jl SEED SECONDS OUT CAND(x2 output),.. POOL(y1) : visible joint zeros: v (11, pattern X) and a left end y (9) of leftT.jl with the same (x,q): 20 unknowns, rank 18; then the stages 11', 12', 13' as in x2.jl.
# output: v (11), kg, yg, g'(5), nu', nodes of 11', 12' (2), y (9)
include("../ends.jl"); include("../leftT.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); rd(f) = [parse.(Float64,split(l)) for l in eachline(f)]; BLAS.set_num_threads(1)
perms(a) = length(a)==1 ? [a] : [[x;p] for (i,x) in enumerate(a) for p in perms(deleteat!(copy(a),i))]; key(v) = (l = sum(abs,v[1:4])/4; [v[1:4]/l;v[5]/l;v[6]/l^2])
ins(y) = [gp(y[1:6]);y[7];zero(y[1]);y[8:9]]; scaley(q,f) = [q[23:28].*f;q[19]*f;q[21]*f;q[22]*f]; G(u) = [resX(u[1:11]);zres(ins(u[12:20]),zdata(u[1:6]))]
function main()
    C = reduce(vcat,rd.(split(ARGS[4],","))); L = reduce(vcat,rd.(ARGS[5:end])); K = hc([key(q[1:6]) for q in L]); pl = perms([1,2,3,4]); sc = [.3,.3,.3,.3,1.,1.]; t0 = time(); io = open(ARGS[3],"a"); cand = Tuple{Float64,Int,Int,Int}[]; n = 0; nz = 0; nw = 0; tl = time(); rs = Float64[]
    for (i,z) in enumerate(C), (a,pm) in enumerate(pl); d = vec(sum(abs2,(K.-key([z[pm];z[5:6]]))./sc;dims=1)); for j in partialsortperm(d,1:4); push!(cand,(sqrt(d[j]),i,a,j)); end; end; sort!(cand); println("cand ",length(C)," left ",length(L)," distances ",[round(cand[min(end,k)][1],sigdigits=2) for k in (1,10,100,1000)]); flush(stdout)
    cand = shuffle(rng,cand[1:min(end,4000)])
    for (d,i,a,j) in cand
        time()-t0>tmax && break; n += 1; v = copy(C[i][1:11]); v[1:4] = v[pl[a]]; q = L[j]; u = [v;scaley(q,sum(abs,v[1:4])/sum(abs,q[1:4]))]; r = trycatch(()->lm(G,u;maxit=120,stepmax=.2)); r===nothing && continue; push!(rs,r[2]); u = r[1]
        if r[2]<1e-10 && maximum(abs,u)<10; v = u[1:11]; D = datX(v); nL = lefthalf(ins(u[12:20]),v[1:6]).x[[1;5:14]]; sv = svdvals(ForwardDiff.jacobian(G,u)); m = m12(D); if m!==nothing && sv[18]>1e-9 && sep(nL)>1e-3 && abs(v[10]-v[11])>1e-3; nz += 1
            for P in planesP(D,rng); P.disc>0 || continue; nd = [0;v[1:4];m.y;v[11];D.X.y2;v[10];P.y;P.n11]; (sep([nd;1])>1e-3 && maximum(abs.(nd.-.5))<2) || continue; nw += 1; println(io,join([v;P.k;P.y;gnu(V6ofP(P.P));P.n11;u[12:20]]," ")); flush(io); nw<=6 && (println("OK d ",round(d,digits=2)," left ",round.(nL,digits=3)," live ",round.(nd,digits=3)," sv ",round.(sv[[1,17,18,19]],sigdigits=2)); flush(stdout)); end; end; end
        if time()-tl>15; tl = time(); println("t ",round(time()-t0)," starts ",n," joint zeros ",nz," written ",nw," small residuals ",count(<(1e-10),rs)); flush(stdout); end
    end
end
main()
